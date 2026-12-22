"""Phase 1 follow-up probe:
1. Exhaustive 2-bit flips of ALL Ferrers matrices for n=11, 12.
2. Targeted search & exact certification of best split witnesses with crossings >= 2
   across n=11..16 (and checking whether any multi-crossing witness beats cross=1).
"""

from __future__ import annotations

import json
import time
from itertools import combinations
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

from exact_eval import certify_witness
from search_split import eval_batch_gaps, stage1_ferrers_baseline
from split_comb import (
    adj_to_hex,
    all_ferrers_matrices,
    are_isomorphic,
    count_2x2_crossings,
    count_2x2_crossings_batch,
    graph_signature,
    is_threshold_peeling,
    sort_incidence,
    split_to_adj,
)


class MultiCrossingPool:
    """Tracks best witnesses for crossings >= 2 (overall and by crossing bucket)."""

    def __init__(self, n: int, max_items: int = 8):
        self.n = n
        self.max_items = max_items
        self.ge2: List[Dict[str, Any]] = []
        self.eq2: List[Dict[str, Any]] = []
        self.ge4: List[Dict[str, Any]] = []

    def _insert(self, bucket: List[Dict[str, Any]], entry: Dict[str, Any]) -> None:
        if len(bucket) >= self.max_items and entry["gap"] <= bucket[-1]["gap"] + 1e-12:
            return
        for idx, ex in enumerate(bucket):
            if ex["sig"] == entry["sig"] and are_isomorphic(ex["A"], entry["A"]):
                if entry["gap"] > ex["gap"] + 1e-12:
                    bucket[idx] = entry
                    bucket.sort(key=lambda e: e["gap"], reverse=True)
                return
        bucket.append(entry)
        bucket.sort(key=lambda e: e["gap"], reverse=True)
        if len(bucket) > self.max_items:
            del bucket[self.max_items :]

    def maybe_add(self, B: np.ndarray, k: int, gap: float, crossings: int, source: str) -> None:
        if crossings < 2:
            return
        need_ge2 = len(self.ge2) < self.max_items or gap > self.ge2[-1]["gap"] + 1e-12
        need_eq2 = crossings == 2 and (len(self.eq2) < self.max_items or gap > self.eq2[-1]["gap"] + 1e-12)
        need_ge4 = crossings >= 4 and (len(self.ge4) < self.max_items or gap > self.ge4[-1]["gap"] + 1e-12)
        if not (need_ge2 or need_eq2 or need_ge4):
            return
        A = split_to_adj(B)
        is_th, _ = is_threshold_peeling(A)
        if is_th:
            return
        c, s = B.shape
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
        if need_ge2:
            self._insert(self.ge2, entry)
        if need_eq2:
            self._insert(self.eq2, entry)
        if need_ge4:
            self._insert(self.ge4, entry)

    def register_batch(
        self, B_batch: np.ndarray, gaps: np.ndarray, crossings: np.ndarray, source: str
    ) -> None:
        mask = crossings >= 2
        if not np.any(mask):
            return
        idx = np.flatnonzero(mask)
        g = gaps[idx]
        c_arr = crossings[idx]
        mx_per_row = g.max(axis=1)
        best_k_per_row = np.argmax(g, axis=1) + 1
        t_ge2 = self.ge2[-1]["gap"] + 1e-12 if len(self.ge2) >= self.max_items else -1e9
        t_eq2 = self.eq2[-1]["gap"] + 1e-12 if len(self.eq2) >= self.max_items else -1e9
        t_ge4 = self.ge4[-1]["gap"] + 1e-12 if len(self.ge4) >= self.max_items else -1e9
        thresh = min(t_ge2, t_eq2, t_ge4)
        hits = np.flatnonzero(mx_per_row > thresh)
        if len(hits) == 0:
            return
        hits = hits[np.argsort(-mx_per_row[hits])]
        for h in hits[:40]:
            oi = int(idx[h])
            self.maybe_add(
                B_batch[oi],
                int(best_k_per_row[h]),
                float(mx_per_row[h]),
                int(c_arr[h]),
                source,
            )


def exhaustive_2flips_all_ferrers(n: int, pool: MultiCrossingPool) -> Tuple[int, float]:
    """Evaluate ALL 2-bit flips of ALL Ferrers matrices for n (feasible for n=11, 12)."""
    t0 = time.perf_counter()
    tested = 0
    best_any_nt = -1e9
    for c, s, Bs in all_ferrers_matrices(n, c_min=2, c_max=n - 2):
        cs = c * s
        if cs < 2:
            continue
        pairs = np.array(list(combinations(range(cs), 2)), dtype=np.int32)
        npairs = len(pairs)
        step = max(1, 16000 // npairs)
        for start in range(0, len(Bs), step):
            sub = Bs[start : start + step]
            M = len(sub)
            flat = sub.reshape(M, cs)
            B2 = np.repeat(flat, npairs, axis=0)
            p_tile = np.tile(pairs, (M, 1))
            rows = np.arange(len(B2))
            B2[rows, p_tile[:, 0]] ^= 1
            B2[rows, p_tile[:, 1]] ^= 1
            B2 = B2.reshape(-1, c, s)
            cross = count_2x2_crossings_batch(B2)
            nt = cross > 0
            if not np.any(nt):
                continue
            B_nt = B2[nt]
            c_nt = cross[nt]
            tested += len(B_nt)
            gaps, _ = eval_batch_gaps(B_nt)
            best_any_nt = max(best_any_nt, float(gaps.max()))
            pool.register_batch(B_nt, gaps, c_nt, source="exhaustive_all_2flips")
    return tested, best_any_nt


def sa_multi_crossing(n: int, seed: int, pool: MultiCrossingPool) -> int:
    """SA targeting split graphs with crossings >= 2 (and >= 4) across n=11..16."""
    rng = np.random.default_rng([seed, n, 999])
    ks_all = np.arange(2, n - 1)
    tested = 0
    for c in range(2, n - 1):
        s = n - c
        chain_k = np.repeat(ks_all, 2)
        min_cross = np.tile(np.array([2, 4]), len(ks_all))
        M = len(chain_k)
        k_idx = chain_k - 1
        ix = np.arange(M)
        for cyc in range(2):
            B = np.zeros((M, c, s), dtype=np.int8)
            for j in range(M):
                r = np.sort(rng.integers(0, s + 1, size=c))[::-1]
                base = np.zeros((c, s), dtype=np.int8)
                for ri_idx, rv in enumerate(r):
                    if rv > 0:
                        base[ri_idx, :rv] = 1
                for _ in range(int(rng.integers(2, 6))):
                    base[rng.integers(c), rng.integers(s)] ^= 1
                B[j] = base
            cross = count_2x2_crossings_batch(B)
            gaps, _ = eval_batch_gaps(B)
            cur_obj = gaps[ix, k_idx] + np.where(cross < min_cross, -2.0 * (min_cross - cross), 0.0)
            steps = 350
            for t in range(steps):
                Bp = B.copy()
                for j in range(M):
                    if rng.random() < 0.5:
                        Bp[j, rng.integers(c), rng.integers(s)] ^= 1
                    else:
                        ones = np.argwhere(Bp[j] == 1)
                        zeros = np.argwhere(Bp[j] == 0)
                        if len(ones) and len(zeros):
                            p1 = ones[rng.integers(len(ones))]
                            p0 = zeros[rng.integers(len(zeros))]
                            Bp[j, p1[0], p1[1]] = 0
                            Bp[j, p0[0], p0[1]] = 1
                        else:
                            Bp[j, rng.integers(c), rng.integers(s)] ^= 1
                cp = count_2x2_crossings_batch(Bp)
                gp, _ = eval_batch_gaps(Bp)
                tested += M
                pool.register_batch(Bp, gp, cp, source="sa_multi_crossing")
                obj_p = gp[ix, k_idx] + np.where(cp < min_cross, -2.0 * (min_cross - cp), 0.0)
                temp = 0.2 * (0.0001 / 0.2) ** (t / max(steps - 1, 1))
                acc = (obj_p - cur_obj) >= temp * np.log(np.maximum(rng.random(M), 1e-15))
                B[acc] = Bp[acc]
                cur_obj[acc] = obj_p[acc]
    return tested


def main() -> None:
    out_dir = Path("/Users/piousvir/Documents/math/five/01-brouwer/agy-split")
    t0 = time.perf_counter()
    report: Dict[str, Any] = {"per_n": []}

    for n in range(11, 17):
        tn = time.perf_counter()
        pool = MultiCrossingPool(n=n, max_items=5)
        ex2_tested = 0
        ex2_best = None
        if n in (11, 12):
            ex2_tested, ex2_best = exhaustive_2flips_all_ferrers(n, pool)

        # Also run structured 2-flips & crossings from Stage 1 seeds
        s1 = stage1_ferrers_baseline(n)
        for k in range(2, n - 1):
            for c, s, B, _ in s1["seeds_by_k"].get(k, [])[:6]:
                cs = c * s
                pairs = np.array(list(combinations(range(cs), 2)), dtype=np.int32)
                B2 = np.repeat(B.reshape(1, cs), len(pairs), axis=0)
                rows = np.arange(len(pairs))
                B2[rows, pairs[:, 0]] ^= 1
                B2[rows, pairs[:, 1]] ^= 1
                B2 = B2.reshape(-1, c, s)
                cross = count_2x2_crossings_batch(B2)
                nt = cross >= 2
                if np.any(nt):
                    gaps, _ = eval_batch_gaps(B2[nt])
                    pool.register_batch(B2[nt], gaps, cross[nt], source="seed_2flips")

        sa_tested = sa_multi_crossing(n, seed=20261219, pool=pool)

        # Certify top witnesses for crossings >= 2, == 2, >= 4
        cert_ge2 = [certify_witness(w["A"], target_k=w["k"], dps=60) | {"source": w["source"]} for w in pool.ge2[:3]]
        cert_eq2 = [certify_witness(w["A"], target_k=w["k"], dps=60) | {"source": w["source"]} for w in pool.eq2[:2]]
        cert_ge4 = [certify_witness(w["A"], target_k=w["k"], dps=60) | {"source": w["source"]} for w in pool.ge4[:2]]

        best_ge2 = cert_ge2[0] if cert_ge2 else None
        dt = time.perf_counter() - tn
        print(
            f"[n={n}] dt={dt:.1f}s | ex2={ex2_tested:,} (best_any={ex2_best}) | sa={sa_tested:,} | "
            f"best_ge2_gap={best_ge2['target_gap_f64']:.10f} (k={best_ge2['target_k']}, "
            f"cross={best_ge2['crossings_2x2']}, ham={best_ge2['hamming_to_ferrers']})",
            flush=True,
        )
        report["per_n"].append(
            {
                "n": n,
                "elapsed_sec": round(dt, 2),
                "exhaustive_2flips_nt_tested": ex2_tested,
                "exhaustive_2flips_best_any_nt_gap": ex2_best,
                "sa_multi_tested": sa_tested,
                "top_ge2_crossings": cert_ge2,
                "top_eq2_crossings": cert_eq2,
                "top_ge4_crossings": cert_ge4,
            }
        )

    report["total_sec"] = round(time.perf_counter() - t0, 2)
    (out_dir / "multi_crossing_witnesses.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"Multi-crossing probe done in {report['total_sec']:.1f}s")


if __name__ == "__main__":
    main()
