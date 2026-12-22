"""Phase 1 computational search for Brouwer's Laplacian eigenvalue sum inequality
on split graphs near (and outside) threshold graphs for n = 11..16.

Inequality: sum_{i=1}^k mu_i(L) <= m + k(k+1)/2, gap_k = LHS - RHS.
"""

from __future__ import annotations

import argparse
import json
import time
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

from exact_eval import certify_witness
from split_comb import (
    adj_to_hex,
    all_ferrers_matrices,
    are_isomorphic,
    batch_split_to_laplacian,
    count_2x2_crossings,
    count_2x2_crossings_batch,
    graph_signature,
    is_threshold_peeling,
    sort_incidence,
    split_to_adj,
)


def eval_batch_gaps(B_batch: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Compute gaps (M, n-1) and edge counts m (M,) for a batch (M, c, s)."""
    M, c, s = B_batch.shape
    n = c + s
    L, m = batch_split_to_laplacian(B_batch)
    vals = np.linalg.eigvalsh(L)[:, ::-1][:, : n - 1]
    ks = np.arange(1, n, dtype=np.int64)
    tri = ks * (ks + 1) // 2
    gaps = vals.cumsum(axis=1) - m[:, None] - tri[None, :]
    return gaps, m


class WitnessPool:
    """Tracks top non-threshold split witnesses per k and overall, deduplicated up to isomorphism."""

    def __init__(self, n: int, max_per_k: int = 3, max_overall: int = 12):
        self.n = n
        self.max_per_k = max_per_k
        self.max_overall = max_overall
        # Each entry: dict(gap, k, c, s, m, crossings, B, A, sig, source)
        self.by_k: Dict[int, List[Dict[str, Any]]] = {k: [] for k in range(1, n)}
        self.overall: List[Dict[str, Any]] = []
        self.near_by_k: Dict[int, List[Dict[str, Any]]] = {k: [] for k in range(1, n)}
        self.near_cap = max(6, n // 2)
        self.ties_or_violations: List[Dict[str, Any]] = []

    def _insert_into(self, bucket: List[Dict[str, Any]], cap: int, entry: Dict[str, Any]) -> None:
        # Fast filter before isomorphism check
        if len(bucket) >= cap and entry["gap"] <= bucket[-1]["gap"] + 1e-12:
            return
        for idx, existing in enumerate(bucket):
            if existing["sig"] == entry["sig"] and are_isomorphic(existing["A"], entry["A"]):
                if entry["gap"] > existing["gap"] + 1e-12:
                    bucket[idx] = entry
                    bucket.sort(key=lambda e: e["gap"], reverse=True)
                return
        bucket.append(entry)
        bucket.sort(key=lambda e: e["gap"], reverse=True)
        if len(bucket) > cap:
            del bucket[cap:]

    def maybe_add(self, B: np.ndarray, k: int, gap: float, crossings: int, source: str) -> None:
        if crossings <= 0:
            return
        c, s = B.shape
        # Fast threshold check against current worst in buckets before building full A
        need_k = len(self.by_k[k]) < self.max_per_k or gap > self.by_k[k][-1]["gap"] + 1e-12
        need_near = crossings <= self.near_cap and (
            len(self.near_by_k[k]) < self.max_per_k or gap > self.near_by_k[k][-1]["gap"] + 1e-12
        )
        need_ov = len(self.overall) < self.max_overall or gap > self.overall[-1]["gap"] + 1e-12
        need_tie = gap > -1e-7
        if not (need_k or need_near or need_ov or need_tie):
            return

        A = split_to_adj(B)
        is_th, _ = is_threshold_peeling(A)
        if is_th:
            return

        entry = {
            "gap": float(gap),
            "k": int(k),
            "c": int(c),
            "s": int(s),
            "m": int(c * (c - 1) // 2 + int(B.sum())),
            "crossings": int(crossings),
            "B": sort_incidence(B),
            "A": A,
            "sig": graph_signature(A),
            "source": source,
        }
        if need_tie:
            # Record for exact verification
            self.ties_or_violations.append(entry)
        if need_k:
            self._insert_into(self.by_k[k], self.max_per_k, entry)
        if need_near:
            self._insert_into(self.near_by_k[k], self.max_per_k, entry)
        if need_ov:
            self._insert_into(self.overall, self.max_overall, entry)

    def register_batch(
        self, B_batch: np.ndarray, gaps: np.ndarray, crossings: np.ndarray, source: str
    ) -> None:
        """Scan evaluated batch and insert any candidates beating bucket thresholds."""
        M, n_minus_1 = gaps.shape
        if M == 0:
            return
        nt_mask = crossings > 0
        if not np.any(nt_mask):
            return
        nt_idx = np.flatnonzero(nt_mask)
        g_nt = gaps[nt_idx]

        # Threshold per k
        ov_thresh = self.overall[-1]["gap"] + 1e-12 if len(self.overall) >= self.max_overall else -1e9
        for k_idx in range(n_minus_1):
            k = k_idx + 1
            k_thresh = self.by_k[k][-1]["gap"] + 1e-12 if len(self.by_k[k]) >= self.max_per_k else -1e9
            near_thresh = (
                self.near_by_k[k][-1]["gap"] + 1e-12
                if len(self.near_by_k[k]) >= self.max_per_k
                else -1e9
            )
            thresh = min(k_thresh, ov_thresh, near_thresh, -1e-7)
            col = g_nt[:, k_idx]
            hits = np.flatnonzero(col > thresh)
            if len(hits) == 0:
                continue
            # Sort descending so we insert best first
            hits = hits[np.argsort(-col[hits])]
            # Limit per-batch checks if bucket is empty initially
            for h in hits[:40]:
                orig_i = int(nt_idx[h])
                self.maybe_add(
                    B_batch[orig_i],
                    k,
                    float(gaps[orig_i, k_idx]),
                    int(crossings[orig_i]),
                    source,
                )


def stage1_ferrers_baseline(n: int) -> Dict[str, Any]:
    """Enumerate all 2^n - 2 Ferrers matrices for n and collect ties & top near-ties."""
    ties_by_k: Dict[int, List[Tuple[int, int, np.ndarray, float]]] = defaultdict(list)
    near_by_k: Dict[int, List[Tuple[int, int, np.ndarray, float]]] = defaultdict(list)
    all_c_mats: Dict[int, np.ndarray] = {}
    total = 0
    total_ties = 0

    for c, s, Bs in all_ferrers_matrices(n, c_min=1, c_max=n - 1):
        total += len(Bs)
        if 2 <= c <= n - 2:
            all_c_mats[c] = Bs
        for start in range(0, len(Bs), 20000):
            chunk = Bs[start : start + 20000]
            gaps, _ = eval_batch_gaps(chunk)
            for k_idx in range(n - 1):
                k = k_idx + 1
                col = gaps[:, k_idx]
                tie_idx = np.flatnonzero(np.abs(col) < 1e-8)
                total_ties += len(tie_idx)
                if 2 <= c <= n - 2:
                    for ti in tie_idx[:20]:
                        ties_by_k[k].append((c, s, chunk[ti], float(col[ti])))
                    strict_idx = np.flatnonzero(col < -1e-8)
                    if len(strict_idx):
                        top_order = strict_idx[np.argsort(-col[strict_idx])[:10]]
                        for si in top_order:
                            near_by_k[k].append((c, s, chunk[si], float(col[si])))

    # Deduplicate and cap seeds per k
    seeds_by_k: Dict[int, List[Tuple[int, int, np.ndarray, float]]] = {}
    for k in range(1, n):
        t_list = ties_by_k[k]
        # Prefer diverse c values among ties
        by_c: Dict[int, List[Tuple[int, int, np.ndarray, float]]] = defaultdict(list)
        for item in t_list:
            by_c[item[0]].append(item)
        picked: List[Tuple[int, int, np.ndarray, float]] = []
        # Round-robin across c
        idx_c = 0
        while len(picked) < 24:
            added = False
            for c_val in sorted(by_c.keys()):
                if idx_c < len(by_c[c_val]):
                    picked.append(by_c[c_val][idx_c])
                    added = True
                    if len(picked) >= 24:
                        break
            if not added:
                break
            idx_c += 1
        n_list = sorted(near_by_k[k], key=lambda x: x[3], reverse=True)[:12]
        seeds_by_k[k] = picked + n_list

    return {
        "total_ferrers": total,
        "total_ties": total_ties,
        "all_c_mats": all_c_mats,
        "seeds_by_k": seeds_by_k,
    }


def stage2_exhaustive_1flips(n: int, all_c_mats: Dict[int, np.ndarray], pool: WitnessPool) -> int:
    """Test ALL 1-bit flips of ALL Ferrers matrices with 2 <= c <= n-2."""
    tested_nt = 0
    for c, Bs in sorted(all_c_mats.items()):
        s = n - c
        cs = c * s
        # Process Ferrers matrices in chunks so expanded 1-flips stay <= 20,000
        step = max(1, 20000 // cs)
        for start in range(0, len(Bs), step):
            sub = Bs[start : start + step]
            M = len(sub)
            B_exp = np.repeat(sub, cs, axis=0)
            ri = np.tile(np.repeat(np.arange(c), s), M)
            ci = np.tile(np.tile(np.arange(s), c), M)
            B_exp[np.arange(len(B_exp)), ri, ci] ^= 1
            cross = count_2x2_crossings_batch(B_exp)
            nt_mask = cross > 0
            B_nt = B_exp[nt_mask]
            cross_nt = cross[nt_mask]
            if len(B_nt) == 0:
                continue
            tested_nt += len(B_nt)
            gaps, _ = eval_batch_gaps(B_nt)
            pool.register_batch(B_nt, gaps, cross_nt, source="stage2_exhaustive_1flip")
    return tested_nt


def stage3_2flips_and_structured_crossings(
    n: int, seeds_by_k: Dict[int, List[Tuple[int, int, np.ndarray, float]]], pool: WitnessPool
) -> int:
    """Exhaustive 2-bit flips and structured multi-crossing perturbations on top Ferrers seeds."""
    # Collect unique seeds grouped by (c, s)
    seeds_by_cs: Dict[Tuple[int, int], Dict[bytes, np.ndarray]] = defaultdict(dict)
    for k in range(1, n - 1):
        for c, s, B, _ in seeds_by_k.get(k, [])[:12]:
            seeds_by_cs[(c, s)][B.tobytes()] = B

    # Also add a few balanced/staircase Ferrers seeds
    for c in range(2, n - 1):
        s = n - c
        # Full staircase
        r = [max(0, min(s, s - i)) for i in range(c)]
        B_stair = np.zeros((c, s), dtype=np.int8)
        for i, ri in enumerate(r):
            if ri > 0:
                B_stair[i, :ri] = 1
        seeds_by_cs[(c, s)][B_stair.tobytes()] = B_stair

    tested_nt = 0
    for (c, s), B_dict in sorted(seeds_by_cs.items()):
        cs = c * s
        pairs = np.array(list(combinations(range(cs), 2)), dtype=np.int32)
        B_list = list(B_dict.values())[:24]  # cap per (c, s) to bound runtime
        generated: List[np.ndarray] = []

        # 3a: All 2-bit flips
        for B in B_list:
            flat = B.reshape(-1)
            B2 = np.repeat(flat[None, :], len(pairs), axis=0)
            rows = np.arange(len(pairs))
            B2[rows, pairs[:, 0]] ^= 1
            B2[rows, pairs[:, 1]] ^= 1
            generated.append(B2.reshape(-1, c, s))

        # 3b: Structured t x t crossing blocks & double crossings on top seeds
        for B in B_list[:8]:
            # Plant t x t identity or anti-identity blocks at valid positions
            for t in (2, 3, 4):
                if t > c or t > s:
                    continue
                for r0 in range(c - t + 1):
                    for c0 in range(s - t + 1):
                        for mode in range(4):
                            M = B.copy()
                            if mode == 0:
                                M[r0 : r0 + t, c0 : c0 + t] = np.eye(t, dtype=np.int8)
                            elif mode == 1:
                                M[r0 : r0 + t, c0 : c0 + t] = np.eye(t, dtype=np.int8)[::-1]
                            elif mode == 2:
                                M[r0 : r0 + t, c0 : c0 + t] ^= np.eye(t, dtype=np.int8)
                            else:
                                M[r0 : r0 + t, c0 : c0 + t] ^= np.eye(t, dtype=np.int8)[::-1]
                            generated.append(M[None, :, :])

            # Add 2x2 crossing along each pair of rows at boundary columns
            row_sums = B.sum(axis=1)
            for r1 in range(c):
                for r2 in range(r1 + 1, c):
                    c1 = min(s - 1, max(0, int(row_sums[r1]) - 1))
                    c2 = min(s - 1, c1 + 1)
                    if c1 == c2 and s >= 2:
                        c1, c2 = s - 2, s - 1
                    if c1 != c2:
                        for pat in ((1, 0, 0, 1), (0, 1, 1, 0)):
                            M = B.copy()
                            M[r1, c1], M[r1, c2], M[r2, c1], M[r2, c2] = pat
                            generated.append(M[None, :, :])

        if not generated:
            continue
        all_gen = np.concatenate(generated, axis=0)
        # Deduplicate raw arrays in chunk
        _, uniq_idx = np.unique(all_gen.reshape(len(all_gen), -1), axis=0, return_index=True)
        all_gen = all_gen[np.sort(uniq_idx)]

        for start in range(0, len(all_gen), 20000):
            chunk = all_gen[start : start + 20000]
            cross = count_2x2_crossings_batch(chunk)
            nt = cross > 0
            chunk_nt = chunk[nt]
            cross_nt = cross[nt]
            if len(chunk_nt) == 0:
                continue
            tested_nt += len(chunk_nt)
            gaps, _ = eval_batch_gaps(chunk_nt)
            pool.register_batch(chunk_nt, gaps, cross_nt, source="stage3_2flip_structured")

    return tested_nt


def stage4_split_annealing(
    n: int,
    seed: int,
    pool: WitnessPool,
    steps: int = 550,
    cycles: int = 3,
    chains_per_kc: int = 2,
) -> int:
    """Batched simulated annealing in split-graph space (c, s, B) across all (k, c)."""
    rng = np.random.default_rng([seed, n, 404])
    ks_all = np.arange(1, n - 1)  # k in 1..n-2 (since n-1, n are strictly <= -2 for non-threshold)
    tri_all = ks_all * (ks_all + 1) // 2
    tested = 0
    near_cap = pool.near_cap

    # Group chains by (c, s) so all matrices in a batch share shape (M, c, s)
    for c in range(2, n - 1):
        s = n - c
        cs = c * s
        # Chains: for each k in 1..n-2, allocate chains_per_kc near-threshold + chains_per_kc general
        chain_k = np.repeat(ks_all, 2 * chains_per_kc)
        is_near_chain = np.tile(
            np.concatenate([np.ones(chains_per_kc, dtype=bool), np.zeros(chains_per_kc, dtype=bool)]),
            len(ks_all),
        )
        M = len(chain_k)
        k_idx = chain_k - 1
        chain_tri = tri_all[k_idx]
        ix = np.arange(M)

        for cyc in range(cycles):
            # Initialize B: mix of existing best witnesses at this (c, k) and perturbed Ferrers
            B = np.zeros((M, c, s), dtype=np.int8)
            for j in range(M):
                k = int(chain_k[j])
                # Use existing pool witness with prob 0.4 on later cycles if same (c, s)
                cands = [w for w in pool.by_k[k] if w["c"] == c]
                if cands and (cyc > 0 or rng.random() < 0.5):
                    base = cands[rng.integers(len(cands))]["B"].copy()
                    # Small perturbation
                    for _ in range(int(rng.integers(1, 3))):
                        base[rng.integers(c), rng.integers(s)] ^= 1
                else:
                    # Random Ferrers + 1 or 2 crossing flips
                    r = np.sort(rng.integers(0, s + 1, size=c))[::-1]
                    base = np.zeros((c, s), dtype=np.int8)
                    for ri_idx, rv in enumerate(r):
                        if rv > 0:
                            base[ri_idx, :rv] = 1
                    # Guarantee non-threshold start if possible
                    for _ in range(int(rng.integers(1, 4))):
                        base[rng.integers(c), rng.integers(s)] ^= 1
                if count_2x2_crossings(base) == 0:
                    # Force a 2x2 crossing
                    r1, r2 = rng.choice(c, size=2, replace=False)
                    c1, c2 = rng.choice(s, size=2, replace=False)
                    base[r1, c1], base[r1, c2] = 1, 0
                    base[r2, c1], base[r2, c2] = 0, 1
                B[j] = base

            cross = count_2x2_crossings_batch(B)
            gaps_init, _ = eval_batch_gaps(B)
            cur_gap = gaps_init[ix, k_idx]
            # Objective penalizes 0 crossings or exceeding near_cap in near-threshold chains
            penalty = np.where(cross == 0, -5.0, 0.0)
            penalty += np.where(is_near_chain & (cross > near_cap), -0.05 * (cross - near_cap), 0.0)
            cur_obj = cur_gap + penalty

            for t in range(steps):
                B_prop = B.copy()
                # Choose move type per chain
                mv = rng.random(M)
                # 1-bit flip (mv < 0.45)
                m1 = mv < 0.45
                if np.any(m1):
                    idx1 = np.flatnonzero(m1)
                    B_prop[idx1, rng.integers(c, size=len(idx1)), rng.integers(s, size=len(idx1))] ^= 1

                # m-preserving 2-bit swap (0.45 <= mv < 0.85)
                m2 = (mv >= 0.45) & (mv < 0.85)
                if np.any(m2):
                    for j in np.flatnonzero(m2):
                        ones = np.argwhere(B_prop[j] == 1)
                        zeros = np.argwhere(B_prop[j] == 0)
                        if len(ones) > 0 and len(zeros) > 0:
                            p1 = ones[rng.integers(len(ones))]
                            p0 = zeros[rng.integers(len(zeros))]
                            B_prop[j, p1[0], p1[1]] = 0
                            B_prop[j, p0[0], p0[1]] = 1
                        else:
                            B_prop[j, rng.integers(c), rng.integers(s)] ^= 1

                # 2-bit arbitrary or 2x2 crossing toggle (mv >= 0.85)
                m3 = mv >= 0.85
                if np.any(m3):
                    for j in np.flatnonzero(m3):
                        if rng.random() < 0.5:
                            for _ in range(2):
                                B_prop[j, rng.integers(c), rng.integers(s)] ^= 1
                        else:
                            r1, r2 = rng.choice(c, size=2, replace=False)
                            c1, c2 = rng.choice(s, size=2, replace=False)
                            if rng.random() < 0.5:
                                B_prop[j, r1, c1], B_prop[j, r1, c2] = 1, 0
                                B_prop[j, r2, c1], B_prop[j, r2, c2] = 0, 1
                            else:
                                B_prop[j, r1, c1], B_prop[j, r1, c2] = 0, 1
                                B_prop[j, r2, c1], B_prop[j, r2, c2] = 1, 0

                cross_prop = count_2x2_crossings_batch(B_prop)
                gaps_prop, _ = eval_batch_gaps(B_prop)
                tested += M
                pool.register_batch(B_prop, gaps_prop, cross_prop, source="stage4_split_sa")

                prop_gap = gaps_prop[ix, k_idx]
                pen_prop = np.where(cross_prop == 0, -5.0, 0.0)
                pen_prop += np.where(
                    is_near_chain & (cross_prop > near_cap), -0.05 * (cross_prop - near_cap), 0.0
                )
                prop_obj = prop_gap + pen_prop

                temp = 0.25 * (0.00005 / 0.25) ** (t / max(steps - 1, 1))
                delta = prop_obj - cur_obj
                accept = (delta >= 0) | (delta >= temp * np.log(np.maximum(rng.random(M), 1e-15)))
                B[accept] = B_prop[accept]
                cur_obj[accept] = prop_obj[accept]
                cross[accept] = cross_prop[accept]

    return tested


def stage5_local_polish_and_duals(n: int, pool: WitnessPool) -> int:
    """Exhaustive 1-bit and 2-bit polish around top witnesses, plus complement dual check."""
    tested = 0
    # Collect unique witnesses from pool
    seeds: List[Tuple[int, np.ndarray]] = []
    seen_sigs = set()
    for w in pool.overall + [x for lst in pool.by_k.values() for x in lst[:1]] + [
        x for lst in pool.near_by_k.values() for x in lst[:1]
    ]:
        sig = (w["sig"], w["c"])
        if sig not in seen_sigs:
            seen_sigs.add(sig)
            seeds.append((w["k"], w["B"]))

    for _, B in seeds:
        c, s = B.shape
        cs = c * s
        # All 1-flips + all 2-flips around B (and complement dual 1-B^T)
        for B_cur, src in [(B, "stage5_polish"), (1 - B.T, "stage5_complement_dual")]:
            c0, s0 = B_cur.shape
            if c0 < 2 or s0 < 2:
                continue
            cs0 = c0 * s0
            flat = B_cur.reshape(-1)
            # 1-flips
            B1 = np.repeat(flat[None, :], cs0, axis=0)
            B1[np.arange(cs0), np.arange(cs0)] ^= 1
            # 2-flips
            pairs = np.array(list(combinations(range(cs0), 2)), dtype=np.int32)
            B2 = np.repeat(flat[None, :], len(pairs), axis=0)
            rows = np.arange(len(pairs))
            B2[rows, pairs[:, 0]] ^= 1
            B2[rows, pairs[:, 1]] ^= 1
            comb_batch = np.concatenate([B_cur[None, :, :], B1.reshape(-1, c0, s0), B2.reshape(-1, c0, s0)], axis=0)
            for start in range(0, len(comb_batch), 10000):
                chunk = comb_batch[start : start + 10000]
                cross = count_2x2_crossings_batch(chunk)
                nt = cross > 0
                if not np.any(nt):
                    continue
                chunk_nt = chunk[nt]
                cross_nt = cross[nt]
                tested += len(chunk_nt)
                gaps, _ = eval_batch_gaps(chunk_nt)
                pool.register_batch(chunk_nt, gaps, cross_nt, source=src)

    return tested


def run_for_n(n: int, seed: int, out_dir: Path) -> Dict[str, Any]:
    t0 = time.perf_counter()
    pool = WitnessPool(n=n, max_per_k=3, max_overall=12)

    t1 = time.perf_counter()
    s1 = stage1_ferrers_baseline(n)
    dt1 = time.perf_counter() - t1

    t2 = time.perf_counter()
    tested2 = stage2_exhaustive_1flips(n, s1["all_c_mats"], pool)
    dt2 = time.perf_counter() - t2

    t3 = time.perf_counter()
    tested3 = stage3_2flips_and_structured_crossings(n, s1["seeds_by_k"], pool)
    dt3 = time.perf_counter() - t3

    t4 = time.perf_counter()
    tested4 = stage4_split_annealing(n, seed, pool, steps=500, cycles=3, chains_per_kc=2)
    dt4 = time.perf_counter() - t4

    t5 = time.perf_counter()
    tested5 = stage5_local_polish_and_duals(n, pool)
    dt5 = time.perf_counter() - t5

    # Exact certification of top overall witnesses + best per k + best near-threshold per k + any ties
    t6 = time.perf_counter()
    to_certify: List[Tuple[str, int, np.ndarray, str]] = []
    for idx, w in enumerate(pool.overall):
        to_certify.append((f"overall_{idx+1}", w["k"], w["A"], w["source"]))
    for k in range(1, n):
        if pool.by_k[k]:
            w = pool.by_k[k][0]
            to_certify.append((f"best_k_{k}", k, w["A"], w["source"]))
        if pool.near_by_k[k]:
            w = pool.near_by_k[k][0]
            to_certify.append((f"near_k_{k}", k, w["A"], w["source"]))
    for idx, w in enumerate(pool.ties_or_violations[:20]):
        to_certify.append((f"tie_or_pos_{idx+1}", w["k"], w["A"], w["source"]))

    # Cache certifications by (hex, k) to avoid duplicate sympy work
    cert_cache: Dict[str, Dict[str, Any]] = {}
    certified_overall: List[Dict[str, Any]] = []
    certified_by_k: Dict[str, Dict[str, Any]] = {}
    certified_near_by_k: Dict[str, Dict[str, Any]] = {}
    verified_ties_or_pos: List[Dict[str, Any]] = []

    for label, k, A, src in to_certify:
        hx = adj_to_hex(A)
        cache_key = f"{hx}:{k}"
        if cache_key not in cert_cache:
            cobj = certify_witness(A, target_k=k, dps=60)
            cobj["source"] = src
            cert_cache[cache_key] = cobj
        cert = cert_cache[cache_key]
        if label.startswith("overall_"):
            certified_overall.append(cert)
        elif label.startswith("best_k_"):
            certified_by_k[str(k)] = cert
        elif label.startswith("near_k_"):
            certified_near_by_k[str(k)] = cert
        elif label.startswith("tie_or_pos_"):
            if float(cert["target_gap_f64"]) > -1e-9:
                verified_ties_or_pos.append(cert)

    dt6 = time.perf_counter() - t6
    total_dt = time.perf_counter() - t0

    best_ov = certified_overall[0] if certified_overall else None
    result = {
        "n": n,
        "seed": seed,
        "timings_sec": {
            "stage1_ferrers": round(dt1, 3),
            "stage2_1flips": round(dt2, 3),
            "stage3_2flips_crossings": round(dt3, 3),
            "stage4_split_sa": round(dt4, 3),
            "stage5_polish": round(dt5, 3),
            "stage6_exact_cert": round(dt6, 3),
            "total": round(total_dt, 3),
        },
        "counts": {
            "ferrers_enumerated": s1["total_ferrers"],
            "ferrers_ties": s1["total_ties"],
            "nonthreshold_tested_stage2": tested2,
            "nonthreshold_tested_stage3": tested3,
            "split_tested_stage4": tested4,
            "nonthreshold_tested_stage5": tested5,
            "total_nonthreshold_evals": tested2 + tested3 + tested4 + tested5,
        },
        "verified_ties_or_violations": verified_ties_or_pos,
        "best_overall": best_ov,
        "top_overall": certified_overall,
        "best_by_k": certified_by_k,
        "best_near_threshold_by_k": certified_near_by_k,
    }

    (out_dir / f"witnesses_n{n}.json").write_text(json.dumps(result, indent=2) + "\n")
    print(
        f"[n={n}] total={total_dt:.1f}s | evals={result['counts']['total_nonthreshold_evals']:,} | "
        f"ties/pos={len(verified_ties_or_pos)} | "
        f"best_gap={best_ov['target_gap_f64']:.10f} (k={best_ov['target_k']}, "
        f"c={best_ov['canonical_c']}, s={best_ov['canonical_s']}, m={best_ov['m']}, "
        f"cross={best_ov['crossings_2x2']}, ham={best_ov['hamming_to_ferrers']}, src={best_ov['source']})",
        flush=True,
    )
    return result


def write_markdown_report(all_results: List[Dict[str, Any]], out_dir: Path) -> None:
    lines: List[str] = []
    lines.append("# Phase 1 Computational Search: Brouwer's Inequality on Near-Threshold Split Graphs ($n = 11..16$)")
    lines.append("")
    lines.append(
        "Target inequality: $S_k(G) = \\sum_{i=1}^k \\mu_i(L(G)) \\le m + \\frac{k(k+1)}{2}$, "
        "with $\\mathrm{gap}_k(G) = S_k(G) - m - \\frac{k(k+1)}{2}$."
    )
    lines.append("")
    lines.append("## Summary Across $n = 11..16$")
    lines.append("")
    lines.append(
        "| $n$ | Non-Thresh Evals | Time (s) | Ties/Violations | Best $k$ | $(c, s)$ | $m$ | Crossings | Hamming Dist | Best $\\mathrm{gap}_k$ (float64) | Source |"
    )
    lines.append("|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|:---|")
    for r in all_results:
        b = r["best_overall"]
        lines.append(
            f"| {r['n']} | {r['counts']['total_nonthreshold_evals']:,} | {r['timings_sec']['total']:.1f} | "
            f"{len(r['verified_ties_or_violations'])} | {b['target_k']} | ({b['canonical_c']}, {b['canonical_s']}) | "
            f"{b['m']} | {b['crossings_2x2']} | {b['hamming_to_ferrers']} | `{b['target_gap_f64']:.12f}` | `{b['source']}` |"
        )
    lines.append("")
    lines.append("## Best Witness Details & Exact Characteristic Polynomials")
    lines.append("")
    for r in all_results:
        b = r["best_overall"]
        lines.append(f"### $n = {r['n']}$ (Best at $k = {b['target_k']}$)")
        lines.append("")
        lines.append(f"- **Gap (50 digits)**: `{b['target_gap_50d']}`")
        lines.append(
            f"- **Split structure**: $c = {b['canonical_c']}$, $s = {b['canonical_s']}$, $m = {b['m']}$, "
            f"degrees = `{b['degrees_desc']}`"
        )
        lines.append(
            f"- **Exact non-threshold verification**: `is_split={b['is_split']}`, "
            f"`is_threshold_peeling={b['is_threshold_peeling']}` (residual $|V|={b['peeling_residual_size']}$), "
            f"`2x2 crossings={b['crossings_2x2']}`, `hamming_to_ferrers={b['hamming_to_ferrers']}`, "
            f"induced $P_4$ = `{b['induced_P4']}` (verified: `{b['induced_P4_verified']}`)"
        )
        lines.append(f"- **Graph hex**: `{b['hex']}`")
        lines.append(f"- **Exact integer eigenvalues**: `{b['charpoly']['integer_eigenvalues']}`")
        lines.append("- **Characteristic polynomial factors** ($\\det(xI - L)$):")
        for fac in b["charpoly"]["factors"]:
            lines.append(f"  - `({fac['expr']})^{fac['mult']}` (degree {fac['degree']})")
        lines.append("- **Sorted incidence matrix $B$** ($c \\times s$):")
        lines.append("```")
        for row in b["B_sorted"]:
            lines.append("  " + " ".join(str(x) for x in row))
        lines.append("```")
        lines.append("")
        lines.append("#### Best Non-Threshold Gap by $k$ ($1 \\le k \\le n-2$)")
        lines.append("")
        lines.append("| $k$ | $(c, s)$ | $m$ | Crossings | Hamming Dist | $\\mathrm{gap}_k$ | Source |")
        lines.append("|---:|:---:|---:|---:|---:|---:|:---|")
        for k in range(1, r["n"] - 1):
            bk = r["best_by_k"].get(str(k))
            if bk:
                lines.append(
                    f"| {k} | ({bk['canonical_c']}, {bk['canonical_s']}) | {bk['m']} | "
                    f"{bk['crossings_2x2']} | {bk['hamming_to_ferrers']} | `{bk['target_gap_f64']:.10f}` | `{bk['source']}` |"
                )
        lines.append("")

    (out_dir / "witness_report.md").write_text("\n".join(lines) + "\n")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--lo", type=int, default=11)
    ap.add_argument("--hi", type=int, default=16)
    ap.add_argument("--seed", type=int, default=20261219)
    ap.add_argument(
        "--out",
        type=Path,
        default=Path("/Users/piousvir/Documents/math/five/01-brouwer/agy-split"),
    )
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    t_start = time.perf_counter()
    all_results: List[Dict[str, Any]] = []
    for n in range(args.lo, args.hi + 1):
        res = run_for_n(n, args.seed, args.out)
        all_results.append(res)

    summary = {
        "lo": args.lo,
        "hi": args.hi,
        "seed": args.seed,
        "total_wall_sec": round(time.perf_counter() - t_start, 3),
        "per_n": [
            {
                "n": r["n"],
                "timings_sec": r["timings_sec"],
                "counts": r["counts"],
                "verified_ties_or_violations_count": len(r["verified_ties_or_violations"]),
                "best_overall_k": r["best_overall"]["target_k"],
                "best_overall_gap_f64": r["best_overall"]["target_gap_f64"],
                "best_overall_gap_50d": r["best_overall"]["target_gap_50d"],
                "best_overall_c": r["best_overall"]["canonical_c"],
                "best_overall_s": r["best_overall"]["canonical_s"],
                "best_overall_m": r["best_overall"]["m"],
                "best_overall_crossings": r["best_overall"]["crossings_2x2"],
                "best_overall_hamming": r["best_overall"]["hamming_to_ferrers"],
                "best_overall_hex": r["best_overall"]["hex"],
                "best_overall_source": r["best_overall"]["source"],
            }
            for r in all_results
        ],
    }
    (args.out / "results_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    write_markdown_report(all_results, args.out)
    print(f"All done in {summary['total_wall_sec']:.1f}s -> {args.out}")


if __name__ == "__main__":
    main()
