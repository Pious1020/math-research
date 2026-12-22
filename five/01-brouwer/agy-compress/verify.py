"""Verification checks for Brouwer Phase 2 (split graph compression & centered Laplacian)."""
import json
import math
from itertools import combinations
from pathlib import Path
import numpy as np


def split_adj(B: np.ndarray) -> np.ndarray:
    c, s = B.shape
    n = c + s
    A = np.zeros((n, n), dtype=int)
    A[:c, :c] = 1 - np.eye(c, dtype=int)
    A[:c, c:] = B
    A[c:, :c] = B.T
    return A


def lap_from_adj(A: np.ndarray) -> np.ndarray:
    return np.diag(A.sum(1)) - A


def lap_eigs(B: np.ndarray) -> np.ndarray:
    L = lap_from_adj(split_adj(B))
    return np.sort(np.linalg.eigvalsh(L))[::-1]


def f_n(t: int) -> float:
    return t - 2 - (math.sqrt(t * t - 4 * t + 8) + math.sqrt(t * t - 4 * t)) / 2


def delta_centered(B: np.ndarray) -> float:
    c, s = B.shape
    ev = lap_eigs(B)
    return (c * s - float(np.sum(np.abs(ev[:-1] - c)))) / 2


def deltas_all(B: np.ndarray) -> np.ndarray:
    c, s = B.shape
    n = c + s
    m = c * (c - 1) // 2 + int(B.sum())
    ev = lap_eigs(B)
    ks = np.arange(1, n + 1)
    return m + ks * (ks + 1) // 2 - ev.cumsum()


def is_threshold_split(B: np.ndarray) -> bool:
    c, _ = B.shape
    for i in range(c):
        for j in range(i + 1, c):
            d = B[i] - B[j]
            if np.any(d == 1) and np.any(d == -1):
                return False
    return True


def ferrers_row(B: np.ndarray) -> np.ndarray:
    c, s = B.shape
    rs = np.sort(B.sum(1))[::-1]
    Bs = np.zeros((c, s), dtype=int)
    for i, r in enumerate(rs):
        Bs[i, :r] = 1
    return Bs


def random_threshold(rng, c, s):
    rl = np.sort(rng.integers(0, s + 1, size=c))[::-1]
    B = np.zeros((c, s), dtype=int)
    for i, r in enumerate(rl):
        B[i, :r] = 1
    return B


def check_theorem1(rng) -> None:
    max_self_dual_err = 0.0
    min_lam_cm1_margin = math.inf
    min_lam_cp1_margin = math.inf
    max_thresh_abs_delta = 0.0
    min_delta_bound_margin = math.inf
    min_delta = math.inf

    for idx in range(4000):
        c = int(rng.integers(1, 13))
        s = int(rng.integers(1, 13))
        if idx < 1000:
            B = random_threshold(rng, c, s)
        else:
            B = (rng.random((c, s)) < rng.uniform(0.0, 1.0)).astype(int)
        ev = lap_eigs(B)
        d = delta_centered(B)
        d_comp = delta_centered(1 - B.T)
        max_self_dual_err = max(max_self_dual_err, abs(d - d_comp))
        if c >= 2:
            min_lam_cm1_margin = min(min_lam_cm1_margin, float(ev[c - 2] - c))
        min_lam_cp1_margin = min(min_lam_cp1_margin, float(c - ev[c]))
        if idx < 1000:
            max_thresh_abs_delta = max(max_thresh_abs_delta, abs(d))
        min_delta = min(min_delta, d)

        all_d = deltas_all(B)
        for k in range(1, c + s + 1):
            tri = (c - k) * (c - k - 1) // 2 if k <= c - 1 else (k - c + 1) * (k - c) // 2
            min_delta_bound_margin = min(min_delta_bound_margin, float(all_d[k - 1] - (d + tri)))

    assert max_self_dual_err < 1e-10
    assert min_lam_cm1_margin > -1e-10
    assert min_lam_cp1_margin > -1e-10
    assert max_thresh_abs_delta < 1e-10
    assert min_delta_bound_margin > -1e-10
    assert min_delta > -1e-10
    print(
        f"[Theorem 1 PASS] self_dual_err={max_self_dual_err:.2e}, "
        f"lam_{{c-1}}-c min={min_lam_cm1_margin:.2e}, c-lam_{{c+1}} min={min_lam_cp1_margin:.2e}, "
        f"thresh |delta| max={max_thresh_abs_delta:.2e}, bound margin min={min_delta_bound_margin:.2e}, "
        f"delta min={min_delta:.2e}"
    )


def check_theorem2(rng) -> None:
    max_frob_err = 0.0
    min_nonthresh_frob_gap = math.inf
    for _ in range(3000):
        c = int(rng.integers(2, 12))
        s = int(rng.integers(2, 12))
        B = (rng.random((c, s)) < rng.uniform(0.05, 0.95)).astype(int)
        ev = lap_eigs(B)
        r = B.sum(1)
        q = B.sum(0)
        lhs = float(np.sum((ev[:-1] - c) ** 2))
        rhs = float(np.sum(r ** 2) + np.sum((c - q) ** 2))
        max_frob_err = max(max_frob_err, abs(lhs - rhs))
        if not is_threshold_split(B):
            Bs = ferrers_row(B)
            gap = int(np.sum(Bs.sum(0) ** 2) - np.sum(q ** 2))
            min_nonthresh_frob_gap = min(min_nonthresh_frob_gap, gap)

    assert max_frob_err < 1e-9
    assert min_nonthresh_frob_gap >= 2

    # Explicit column Kelmans counterexample (no zero rows)
    B_ce = np.array(
        [
            [0, 1, 0, 1, 0, 1],
            [1, 1, 0, 0, 0, 0],
            [0, 1, 0, 1, 0, 1],
            [0, 1, 1, 1, 1, 0],
            [0, 1, 0, 0, 1, 0],
            [0, 1, 0, 0, 0, 1],
            [0, 1, 1, 1, 0, 1],
        ],
        dtype=int,
    )
    assert (B_ce.sum(1) > 0).all()
    B_ce2 = B_ce.copy()
    B_ce2[:, 0] = B_ce[:, 0] | B_ce[:, 4]
    B_ce2[:, 4] = B_ce[:, 0] & B_ce[:, 4]
    c = 7
    drop_sc = float(lap_eigs(B_ce2)[:c].sum() - lap_eigs(B_ce)[:c].sum())
    assert drop_sc < -0.02

    # Verify rank-2 identity L(G') - L(G) = alpha alpha^T - beta beta^T
    A1, A2 = split_adj(B_ce), split_adj(B_ce2)
    diff_L = lap_from_adj(A2) - lap_from_adj(A1)
    # In B_ce, col 0 has {1}, col 4 has {3,4}. Union goes to col 0, intersection to col 4.
    # So Y = S_4 \ S_0 = {3, 4}, y = 2, a = c+0 = 7, b = c+4 = 11.
    y = 2
    alpha = np.zeros(13)
    beta = np.zeros(13)
    alpha[7] = math.sqrt(y)
    beta[11] = math.sqrt(y)
    for v in (3, 4):
        alpha[v] -= 1.0 / math.sqrt(y)
        beta[v] -= 1.0 / math.sqrt(y)
    rank2_err = float(np.max(np.abs(diff_L - (np.outer(alpha, alpha) - np.outer(beta, beta)))))
    assert rank2_err < 1e-12

    # Verify stripped matrix N fails ||N||_1 <= cs on P4
    P4 = np.array([[0, 1], [1, 0]], dtype=int)
    N = np.block([[np.diag(P4.sum(1)), -P4], [-P4.T, -np.diag(2 - P4.sum(0))]])
    nuc_N = float(np.sum(np.abs(np.linalg.eigvalsh(N))))
    assert abs(nuc_N - 4 * math.sqrt(2)) < 1e-12 and nuc_N > 4

    print(
        f"[Theorem 2 PASS] frob_err={max_frob_err:.2e}, min_nonthresh_frob_gap={min_nonthresh_frob_gap}, "
        f"col_kelmans_sc_drop={drop_sc:.6f}, rank2_err={rank2_err:.2e}, ||N(P4)||_1={nuc_N:.6f}"
    )


def check_theorem3(rng) -> None:
    max_spec_err = 0.0
    max_gap_err = 0.0
    min_lb_margin = math.inf
    for t in range(4, 25):
        u = t - 2
        ft = f_n(t)
        ft_rat = 8.0 / ((u * u + math.sqrt(u ** 4 - 16)) * (u + (math.sqrt(u * u + 4) + math.sqrt(u * u - 4)) / 2))
        assert abs(ft - ft_rat) < 1e-14
        lb = 2.0 / (u ** 3)
        assert ft > lb
        min_lb_margin = min(min_lb_margin, ft - lb)
        if t > 4:
            assert ft < f_n(t - 1)

        # Build G_0(H) with random H on t-4 vertices
        h = t - 4
        A_H = np.zeros((h, h), dtype=int)
        if h > 1:
            tri = np.triu((rng.random((h, h)) < 0.45).astype(int), 1)
            A_H = tri + tri.T
        A = np.zeros((t, t), dtype=int)
        # indices: 0=u1, 1=u2, 2=v1, 3=v2, 4..t-1=H
        A[0, 1] = A[1, 0] = 1
        A[0, 3] = A[3, 0] = 1  # u1-v2
        A[1, 2] = A[2, 1] = 1  # u2-v1
        if h > 0:
            A[0, 4:] = A[4:, 0] = 1
            A[1, 4:] = A[4:, 1] = 1
            A[4:, 4:] = A_H
        ev = np.sort(np.linalg.eigvalsh(lap_from_adj(A)))[::-1]
        if h > 0:
            ev_H = np.sort(np.linalg.eigvalsh(lap_from_adj(A_H)))[::-1]
            pred = np.sort(
                np.concatenate(
                    [
                        [
                            (t + math.sqrt(t * t - 4 * t + 8)) / 2,
                            (t - math.sqrt(t * t - 4 * t + 8)) / 2,
                            (t + math.sqrt(t * t - 4 * t)) / 2,
                            (t - math.sqrt(t * t - 4 * t)) / 2,
                            0.0,
                        ],
                        ev_H[:-1] + 2.0,
                    ]
                )
            )[::-1]
        else:
            pred = np.array([2 + math.sqrt(2), 2.0, 2 - math.sqrt(2), 0.0])
        max_spec_err = max(max_spec_err, float(np.max(np.abs(ev - pred))))

        # Verify Delta_k(G_0(H)) = Delta_{k-2}(H) + f(t) for 2 <= k <= t-3
        m_G = int(A.sum() // 2)
        m_H = int(A_H.sum() // 2)
        for k in range(2, t - 2):
            if h == 0:
                continue
            if k > t - 3:
                continue
            dG = m_G + k * (k + 1) // 2 - float(ev[:k].sum())
            dH = m_H + (k - 2) * (k - 1) // 2 - float(ev_H[: k - 2].sum())
            max_gap_err = max(max_gap_err, abs(dG - (dH + ft)))

    # Verify against all certified strict cases in ../certified.json
    cert_path = Path(__file__).resolve().parent.parent / "certified.json"
    cert = json.loads(cert_path.read_text())
    max_cert_err = 0.0
    for n_str, entry in sorted(cert.items(), key=lambda kv: int(kv[0])):
        n = int(n_str)
        st = entry["strict"]
        max_cert_err = max(max_cert_err, abs((-st["gap"]) - f_n(n)))
    assert max_spec_err < 1e-11
    assert max_gap_err < 1e-11
    assert max_cert_err < 1e-11
    print(
        f"[Theorem 3 PASS] spec_err={max_spec_err:.2e}, gap_id_err={max_gap_err:.2e}, "
        f"min(f(t)-2/(t-2)^3)={min_lb_margin:.2e}, certified_match_err={max_cert_err:.2e}"
    )


def check_theorem4(rng) -> None:
    max_proj_err = 0.0
    max_schur_err = 0.0
    for _ in range(500):
        c = int(rng.integers(2, 10))
        s = int(rng.integers(2, 10))
        n = c + s
        B = (rng.random((c, s)) < rng.uniform(0.1, 0.9)).astype(float)
        L = lap_from_adj(split_adj(B.astype(int))).astype(float)
        # Ensure we pick a top-c eigenbasis orthogonal to 1_n (always exists since L 1_n = 0 and c <= n-1)
        evals, evecs = np.linalg.eigh(L)
        order = np.argsort(-evals)
        evals = evals[order]
        evecs = evecs[:, order]
        # Shift 1_n down by adding -100 * 1_n 1_n^T / n so its eigenvalue is -100 while all others are unchanged
        L_shift = L - (100.0 / n) * np.ones((n, n))
        ev_s, vec_s = np.linalg.eigh(L_shift)
        ord_s = np.argsort(-ev_s)
        U = vec_s[:, ord_s[:c]]
        P = U @ U.T
        assert np.linalg.norm(P @ np.ones(n)) < 1e-10
        Q = np.eye(c) - P[:c, :c]
        R = P[:c, c:]
        S = P[c:, c:]
        D_C = np.diag(B.sum(1))
        D_Ibar = np.diag(c - B.sum(0))
        m = c * (c - 1) / 2 + float(B.sum())
        lhs = m + c * (c + 1) / 2 - float(evals[:c].sum())
        rhs = float(
            np.trace(D_C @ Q)
            + np.trace(D_Ibar @ S)
            + 2.0 * np.trace(B.T @ R)
            + np.ones(s) @ S @ np.ones(s)
        )
        max_proj_err = max(max_proj_err, abs(lhs - rhs))

        # Schur inertia check for several mu > 0
        for mu in (0.1, 0.7, 2.3):
            n_plus_M = int(np.sum(evals - c > mu))
            S_mu = D_C - np.ones((c, c)) - mu * np.eye(c) + B @ np.diag(1.0 / (c - B.sum(0) + mu)) @ B.T
            n_plus_S = int(np.sum(np.linalg.eigvalsh(S_mu) > 1e-10))
            max_schur_err = max(max_schur_err, abs(n_plus_M - n_plus_S))

    assert max_proj_err < 1e-10
    assert max_schur_err == 0
    print(f"[Theorem 4 PASS] proj_id_err={max_proj_err:.2e}, schur_inertia_err={max_schur_err}")


if __name__ == "__main__":
    rng = np.random.default_rng(20261219)
    check_theorem1(rng)
    check_theorem2(rng)
    check_theorem3(rng)
    check_theorem4(rng)
    print("ALL CHECKS PASSED.")
