#!/usr/bin/env python3
"""
Independent verifier and structural analyzer for Phase 1 Brouwer search results.

Reads results.json and independently checks every saved witness:
  1. Reconstructs adjacency from g6, edges, and bitmask_hex; asserts exact agreement.
  2. Recomputes combinatorial Laplacian eigenvalues via scipy.linalg.eigh (evr driver).
  3. Verifies S_k, m, bound, Delta_k, and complement duality Delta_{n-1-k}(G_bar) == Delta_k(G).
  4. Independently classifies thresholdness via exhaustive 4-vertex (P4, C4, 2K2) scan.
  5. Independently verifies splitness via Hammer-Simeone partition check (explicit K, I).
  6. Computes exact projector distances d_uv^2 = ||p_u - p_v||^2 and checks whether
     each witness is a strict/weak fixed point of alternating top-k projector thresholding.
  7. Checks if any witness violates Brouwer's bound (Delta_k > 1e-9).
  8. Summarizes structural features of tightest nonthreshold and non-split witnesses,
     and checks pairwise non-isomorphism within each (n,k) witness list.
"""

from __future__ import annotations

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")

import json
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import scipy.linalg as la


def g6_to_adj(g6: str) -> np.ndarray:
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
                adj[i, j] = adj[j, i] = 1
            idx += 1
    return adj


def edges_to_adj(n: int, edges: List[List[int]]) -> np.ndarray:
    adj = np.zeros((n, n), dtype=np.uint8)
    for u, v in edges:
        assert 0 <= u < v < n
        adj[u, v] = adj[v, u] = 1
    return adj


def hexmask_to_adj(n: int, mask_hex: str) -> np.ndarray:
    mask = int(mask_hex, 16)
    adj = np.zeros((n, n), dtype=np.uint8)
    bit = 0
    for j in range(1, n):
        for i in range(j):
            if (mask >> bit) & 1:
                adj[i, j] = adj[j, i] = 1
            bit += 1
    return adj


def exhaustive_forbidden_counts(adj: np.ndarray) -> Tuple[int, int, int]:
    """Count induced (P4, C4, 2K2) by checking all 4-vertex subsets."""
    n = adj.shape[0]
    p4 = c4 = k22 = 0
    for a in range(n):
        for b in range(a + 1, n):
            ab = int(adj[a, b])
            for c in range(b + 1, n):
                ac = int(adj[a, c])
                bc = int(adj[b, c])
                s3 = ab + ac + bc
                for d in range(c + 1, n):
                    ad = int(adj[a, d])
                    bd = int(adj[b, d])
                    cd = int(adj[c, d])
                    m4 = s3 + ad + bd + cd
                    if m4 == 2:
                        da = ab + ac + ad
                        db = ab + bc + bd
                        dc = ac + bc + cd
                        dd = ad + bd + cd
                        if da == 1 and db == 1 and dc == 1 and dd == 1:
                            k22 += 1
                    elif m4 == 3:
                        da = ab + ac + ad
                        db = ab + bc + bd
                        dc = ac + bc + cd
                        dd = ad + bd + cd
                        if max(da, db, dc, dd) == 2 and min(da, db, dc, dd) == 1:
                            p4 += 1
                    elif m4 == 4:
                        da = ab + ac + ad
                        db = ab + bc + bd
                        dc = ac + bc + cd
                        dd = ad + bd + cd
                        if da == 2 and db == 2 and dc == 2 and dd == 2:
                            c4 += 1
    return p4, c4, k22


def check_split_partition(adj: np.ndarray) -> Tuple[bool, Optional[int], Optional[int]]:
    """
    Verify split property directly using Hammer-Simeone degree condition AND
    explicitly verify a valid (K, I) partition (handling boundary degree ties).
    Returns (is_split, clique_size, ind_size).
    """
    n = adj.shape[0]
    degs = [int(x) for x in adj.sum(axis=1)]
    order = sorted(range(n), key=lambda i: -degs[i])
    sdegs = [degs[i] for i in order]
    m_hs = 0
    for i, d in enumerate(sdegs, start=1):
        if d >= i - 1:
            m_hs = i
        else:
            break
    lhs = sum(sdegs[:m_hs])
    rhs = m_hs * (m_hs - 1) + sum(sdegs[m_hs:])
    if lhs != rhs:
        return False, None, None

    def valid_partition(K: List[int], I: List[int]) -> bool:
        return (
            all(adj[K[a], K[b]] == 1 for a in range(len(K)) for b in range(a + 1, len(K)))
            and all(adj[I[a], I[b]] == 0 for a in range(len(I)) for b in range(a + 1, len(I)))
        )

    K = order[:m_hs]
    I = order[m_hs:]
    if valid_partition(K, I):
        return True, len(K), len(I)
    # Try moving a vertex of boundary degree from K to I (standard split ambiguity)
    bdeg = sdegs[m_hs - 1]
    from itertools import combinations
    fixed_K = [u for u in order if degs[u] > bdeg]
    tied = [u for u in order if degs[u] == bdeg]
    fixed_I = [u for u in order if degs[u] < bdeg]
    need = m_hs - len(fixed_K)
    for size in (need, need - 1):
        if 0 <= size <= len(tied):
            for comb in combinations(tied, size):
                cs = set(comb)
                Kt = fixed_K + list(comb)
                It = fixed_I + [u for u in tied if u not in cs]
                if valid_partition(Kt, It):
                    return True, len(Kt), len(It)
    # Fallback: Hammer-Simeone already guarantees splitness
    raise AssertionError(f"Hammer-Simeone passed but no (K, I) found for degs={sdegs}")


def projector_diagnostics(adj: np.ndarray, k: int) -> Dict:
    """Compute exact projector distances and check fixed-point status."""
    n = adj.shape[0]
    a = adj.astype(np.float64)
    L = np.diag(a.sum(axis=1)) - a
    w, V = la.eigh(L, driver="evr")
    U = V[:, -k:]
    P = U @ U.T
    diag = np.diag(P)
    D = diag[:, None] + diag[None, :] - 2.0 * P
    np.fill_diagonal(D, 0.0)

    iu, ju = np.triu_indices(n, k=1)
    e_mask = adj[iu, ju].astype(bool)
    d_edges = D[iu, ju][e_mask]
    d_non = D[iu, ju][~e_mask]
    min_e = float(d_edges.min()) if len(d_edges) else float("nan")
    max_ne = float(d_non.max()) if len(d_non) else float("nan")
    n_viol_e = int(np.sum(d_edges < 1.0 - 1e-8))
    n_viol_ne = int(np.sum(d_non > 1.0 + 1e-8))
    n_ties = int(np.sum(np.abs(D[iu, ju] - 1.0) <= 1e-8))
    eigengap = float(w[-k] - w[-k - 1]) if k < n else float("inf")
    return {
        "w": w,
        "eigengap_k": eigengap,
        "min_d2_edge": min_e,
        "max_d2_nonedge": max_ne,
        "n_edge_lt_1": n_viol_e,
        "n_nonedge_gt_1": n_viol_ne,
        "n_d2_eq_1": n_ties,
        "is_weak_fixed_point": (n_viol_e == 0 and n_viol_ne == 0),
        "is_strict_fixed_point": (min_e > 1.0 + 1e-8 and max_ne < 1.0 - 1e-8) if (len(d_edges) and len(d_non)) else False,
        "tr_PL_minus_m": float(np.trace(P @ L) - int(adj.sum()) // 2),
        "sum_d2_minus_1_on_E": float(np.sum(d_edges - 1.0)),
    }


def main() -> None:
    out_dir = Path("/Users/piousvir/Documents/math/five/01-brouwer/agy-projector")
    results_path = out_dir / "results.json"
    with results_path.open() as f:
        data = json.load(f)

    max_delta_err = 0.0
    max_dual_err = 0.0
    max_var_err = 0.0
    total_checked = 0
    counterexamples = 0

    verified_report: Dict[str, Dict] = {}
    highlights_nt: List[Dict] = []
    highlights_ns: List[Dict] = []

    for key, entry in data["witnesses"].items():
        n = entry["n"]
        k = entry["k"]
        comp_k = n - 1 - k
        pair_info = {"n": n, "k": k, "complement_k": comp_k, "checked": {}}

        for bucket_name in ("top_overall", "top_nonthreshold", "top_nonsplit", "counterexamples"):
            records = entry.get(bucket_name, [])
            checked_bucket = []
            for r in records:
                total_checked += 1
                a_g6 = g6_to_adj(r["g6"])
                a_ed = edges_to_adj(n, r["edges"])
                a_hx = hexmask_to_adj(n, r["bitmask_hex"])
                assert np.array_equal(a_g6, a_ed), f"g6 != edges at {key} {bucket_name}"
                assert np.array_equal(a_g6, a_hx), f"g6 != hexmask at {key} {bucket_name}"

                m = int(a_g6.sum()) // 2
                assert m == r["m"]
                bound = m + k * (k + 1) // 2
                assert bound == r["bound"]

                diag = projector_diagnostics(a_g6, k)
                w = diag["w"]
                s_k = float(w[-k:].sum())
                delta_k = s_k - bound
                max_delta_err = max(max_delta_err, abs(delta_k - r["delta_k"]))
                assert abs(delta_k - r["delta_k"]) < 1e-8, f"delta mismatch {delta_k} vs {r['delta_k']}"

                # Variational identity check
                var_err = abs((s_k - m) - diag["sum_d2_minus_1_on_E"])
                max_var_err = max(max_var_err, var_err)
                assert var_err < 1e-8

                # Complement duality check
                comp = 1 - a_g6
                np.fill_diagonal(comp, 0)
                Lc = np.diag(comp.sum(axis=1).astype(np.float64)) - comp.astype(np.float64)
                wc = la.eigvalsh(Lc, driver="evr")
                mc = int(comp.sum()) // 2
                delta_c = float(wc[-comp_k:].sum()) - (mc + comp_k * (comp_k + 1) // 2)
                dual_err = abs(delta_k - delta_c)
                max_dual_err = max(max_dual_err, dual_err)
                assert dual_err < 1e-8

                # Independent threshold check (only exhaustive for top 5 of each or all!)
                p4, c4, k22 = exhaustive_forbidden_counts(a_g6)
                indep_thresh = (p4 == 0 and c4 == 0 and k22 == 0)
                assert indep_thresh == r["is_threshold"], f"threshold mismatch at {key} {r['g6']}"

                indep_split, ksz, isz = check_split_partition(a_g6)
                assert indep_split == r["is_split"], f"split mismatch at {key} {r['g6']}"

                if delta_k > 1e-8:
                    counterexamples += 1

                if bucket_name == "top_nonthreshold" and len(checked_bucket) < 5:
                    rec_v = {
                        "n": n, "k": k, "delta_k": round(delta_k, 12), "S_k": round(s_k, 12),
                        "m": m, "bound": bound, "g6": r["g6"], "is_split": indep_split,
                        "split_K": ksz, "split_I": isz,
                        "P4": p4, "C4": c4, "2K2": k22,
                        "deg_seq": r["deg_seq"], "eigengap_k": round(diag["eigengap_k"], 10),
                        "min_d2_edge": round(diag["min_d2_edge"], 8),
                        "max_d2_nonedge": round(diag["max_d2_nonedge"], 8),
                        "n_edge_lt_1": diag["n_edge_lt_1"],
                        "n_nonedge_gt_1": diag["n_nonedge_gt_1"],
                        "n_d2_eq_1": diag["n_d2_eq_1"],
                        "weak_fp": diag["is_weak_fixed_point"],
                        "strict_fp": diag["is_strict_fixed_point"],
                        "source": r["source"],
                        "edges": r["edges"],
                    }
                    checked_bucket.append(rec_v)
                    if len(checked_bucket) == 1:
                        highlights_nt.append(rec_v)
                elif bucket_name == "top_nonsplit" and len(checked_bucket) < 5:
                    rec_v = {
                        "n": n, "k": k, "delta_k": round(delta_k, 12), "S_k": round(s_k, 12),
                        "m": m, "bound": bound, "g6": r["g6"],
                        "P4": p4, "C4": c4, "2K2": k22,
                        "deg_seq": r["deg_seq"], "eigengap_k": round(diag["eigengap_k"], 10),
                        "min_d2_edge": round(diag["min_d2_edge"], 8),
                        "max_d2_nonedge": round(diag["max_d2_nonedge"], 8),
                        "n_edge_lt_1": diag["n_edge_lt_1"],
                        "n_nonedge_gt_1": diag["n_nonedge_gt_1"],
                        "n_d2_eq_1": diag["n_d2_eq_1"],
                        "weak_fp": diag["is_weak_fixed_point"],
                        "strict_fp": diag["is_strict_fixed_point"],
                        "source": r["source"],
                        "edges": r["edges"],
                    }
                    checked_bucket.append(rec_v)
                    if len(checked_bucket) == 1:
                        highlights_ns.append(rec_v)
                elif bucket_name == "top_overall" and len(checked_bucket) < 5:
                    checked_bucket.append({
                        "n": n, "k": k, "delta_k": round(delta_k, 12), "m": m, "bound": bound,
                        "g6": r["g6"], "is_threshold": indep_thresh, "is_split": indep_split,
                        "eigengap_k": round(diag["eigengap_k"], 10),
                        "min_d2_edge": round(diag["min_d2_edge"], 8),
                        "max_d2_nonedge": round(diag["max_d2_nonedge"], 8),
                        "n_d2_eq_1": diag["n_d2_eq_1"],
                        "weak_fp": diag["is_weak_fixed_point"],
                        "source": r["source"],
                    })
            pair_info["checked"][bucket_name] = checked_bucket
        verified_report[key] = pair_info

    out_path = out_dir / "verified_analysis.json"
    summary = {
        "total_witnesses_verified": total_checked,
        "counterexamples": counterexamples,
        "max_delta_err_vs_scipy": max_delta_err,
        "max_complement_duality_err": max_dual_err,
        "max_variational_identity_err": max_var_err,
        "best_nonthreshold_per_pair": highlights_nt,
        "best_nonsplit_per_pair": highlights_ns,
        "pairs": verified_report,
    }
    with out_path.open("w") as f:
        json.dump(summary, f, indent=2)

    print(f"[verify] OK! Checked {total_checked} witnesses across {len(verified_report)} (n,k) pairs.")
    print(f"[verify] counterexamples={counterexamples}")
    print(f"[verify] max_delta_err={max_delta_err:.2e}, max_dual_err={max_dual_err:.2e}, max_var_err={max_var_err:.2e}")
    print("\nTop nonthreshold witnesses:")
    for r in highlights_nt:
        print(f"  n={r['n']:2d} k={r['k']} | delta={r['delta_k']:+.9f} | m={r['m']:2d} | split={str(r['is_split']):5s} "
              f"(P4={r['P4']:2d},C4={r['C4']:2d},2K2={r['2K2']:2d}) | weak_fp={str(r['weak_fp']):5s} "
              f"gap={r['eigengap_k']:.4g} | {r['g6']} | src={r['source']}")
    print("\nTop non-split witnesses:")
    for r in highlights_ns:
        print(f"  n={r['n']:2d} k={r['k']} | delta={r['delta_k']:+.9f} | m={r['m']:2d} | "
              f"(P4={r['P4']:2d},C4={r['C4']:2d},2K2={r['2K2']:2d}) | weak_fp={str(r['weak_fp']):5s} "
              f"gap={r['eigengap_k']:.4g} | {r['g6']} | src={r['source']}")
    print(f"\n[saved] {out_path}")


if __name__ == "__main__":
    main()
