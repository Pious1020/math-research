"""Exact symbolic characteristic polynomial, high-precision Laplacian spectrum,
and combinatorial witness certification for split graphs.
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional, Tuple
import numpy as np
import sympy as sp
import mpmath as mp

from split_comb import (
    adj_to_hex,
    count_2x2_crossings,
    find_2x2_crossings,
    find_induced_P4,
    is_split_exact,
    is_threshold_peeling,
    min_hamming_to_threshold,
    sort_incidence,
    split_to_adj,
    verify_induced_P4,
)


def laplacian_from_adj(A: np.ndarray) -> np.ndarray:
    """Return integer Laplacian matrix L = D - A."""
    deg = A.sum(axis=1, dtype=np.int64)
    L = -A.astype(np.int64)
    np.fill_diagonal(L, deg)
    return L


def exact_charpoly_factors(L: np.ndarray) -> Dict[str, Any]:
    """Compute exact integer characteristic polynomial det(xI - L) and its Z[x] factorization."""
    x = sp.Symbol("x")
    M = sp.Matrix(L.tolist())
    poly = sp.Poly(M.charpoly(x).as_expr(), x)
    content, factors = sp.factor_list(poly.as_expr())
    int_eigs: List[Tuple[int, int]] = []
    irred_factors: List[Dict[str, Any]] = []
    for fac_expr, mult in factors:
        p = sp.Poly(fac_expr, x)
        deg = p.degree()
        if deg == 1:
            root = sp.solve(fac_expr, x)[0]
            if root.is_Integer:
                int_eigs.append((int(root), int(mult)))
            irred_factors.append({"expr": str(fac_expr), "degree": 1, "mult": int(mult)})
        else:
            irred_factors.append({"expr": str(fac_expr), "degree": int(deg), "mult": int(mult)})
    int_eigs.sort(reverse=True)
    return {
        "charpoly": str(poly.as_expr()),
        "content": int(content),
        "integer_eigenvalues": int_eigs,
        "factors": irred_factors,
    }


def high_precision_spectrum(L: np.ndarray, dps: int = 60) -> Tuple[List[mp.mpf], List[float]]:
    """Compute sorted descending Laplacian eigenvalues at `dps` decimal digits using mpmath."""
    mp.mp.dps = dps
    n = len(L)
    M_mp = mp.matrix([[mp.mpf(int(L[i, j])) for j in range(n)] for i in range(n)])
    vals_mp, _ = mp.eigsy(M_mp)
    # mp.eigsy returns ascending eigenvalues
    vals_desc = sorted([v for v in vals_mp], reverse=True)
    vals_f64 = [float(v) for v in vals_desc]
    return vals_desc, vals_f64


def certify_witness(A: np.ndarray, target_k: Optional[int] = None, dps: int = 60) -> Dict[str, Any]:
    """Produce a full exact combinatorial and spectral certificate for graph A."""
    n = len(A)
    L = laplacian_from_adj(A)
    deg = A.sum(axis=1, dtype=np.int64)
    m = int(deg.sum()) // 2

    # Combinatorial checks
    is_split, K, I = is_split_exact(A)
    is_thresh_peel, peel_residual = is_threshold_peeling(A)
    p4 = find_induced_P4(A)
    p4_verified = verify_induced_P4(A, p4) if p4 is not None else False

    B_canon = None
    crossings = None
    sample_crossings: List[Tuple[int, int, int, int, str]] = []
    hamming_to_ferrers = None
    if is_split:
        B_raw = A[np.ix_(K, I)]
        B_canon = sort_incidence(B_raw)
        crossings = count_2x2_crossings(B_canon)
        sample_crossings = find_2x2_crossings(B_canon, limit=5)
        hamming_to_ferrers, _ = min_hamming_to_threshold(A)
        assert (crossings == 0) == is_thresh_peel, (
            f"Combinatorial mismatch: crossings={crossings}, is_thresh_peel={is_thresh_peel}"
        )

    # Spectral checks
    vals_mp, vals_f64 = high_precision_spectrum(L, dps=dps)
    vals_np = np.linalg.eigvalsh(L.astype(np.float64))[::-1]
    max_eig_diff = float(np.max(np.abs(vals_np - np.array(vals_f64))))

    mp.mp.dps = dps
    gaps_mp: List[mp.mpf] = []
    running = mp.mpf(0)
    for k in range(1, n):
        running += vals_mp[k - 1]
        rhs = mp.mpf(m + k * (k + 1) // 2)
        gaps_mp.append(running - rhs)

    gaps_f64 = [float(g) for g in gaps_mp]
    best_k_idx = max(range(n - 1), key=lambda idx: gaps_mp[idx])
    best_k = best_k_idx + 1
    eval_k = target_k if target_k is not None else best_k

    # Exact charpoly
    cp_info = exact_charpoly_factors(L)

    # Sanity checks
    assert abs(float(sum(vals_mp)) - 2 * m) < 1e-30, "Trace check failed"
    assert abs(float(vals_mp[-1])) < 1e-30, "Zero eigenvalue check failed"

    return {
        "n": n,
        "m": m,
        "hex": adj_to_hex(A),
        "degrees_desc": sorted([int(d) for d in deg], reverse=True),
        "is_split": is_split,
        "canonical_c": len(K) if is_split else None,
        "canonical_s": len(I) if is_split else None,
        "B_sorted": B_canon.tolist() if B_canon is not None else None,
        "is_threshold_peeling": is_thresh_peel,
        "peeling_residual_size": len(peel_residual),
        "peeling_residual_vertices": peel_residual,
        "crossings_2x2": crossings,
        "sample_crossings": [list(x) for x in sample_crossings],
        "hamming_to_ferrers": hamming_to_ferrers,
        "induced_P4": list(p4) if p4 is not None else None,
        "induced_P4_verified": p4_verified,
        "target_k": int(eval_k),
        "target_gap_f64": gaps_f64[eval_k - 1],
        "target_gap_50d": mp.nstr(gaps_mp[eval_k - 1], 50),
        "best_k": int(best_k),
        "best_gap_f64": gaps_f64[best_k - 1],
        "best_gap_50d": mp.nstr(gaps_mp[best_k - 1], 50),
        "all_gaps_f64": gaps_f64,
        "eigenvalues_f64": vals_f64,
        "max_np_vs_mp60_eig_diff": max_eig_diff,
        "charpoly": cp_info,
    }
