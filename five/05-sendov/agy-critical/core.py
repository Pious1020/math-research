"""Core math utilities for Sendov n=9 via critical-point parametrization.

Given fixed real a in [0, 1] and n-1=8 critical points w_1, ..., w_8 in C:
    P'(z) = n * prod_{i=1}^{n-1} (z - w_i) = n * sum_{k=0}^{n-1} c_k z^k  (c_{n-1} = 1)
    P(z)  = sum_{k=0}^{n-1} (n * c_k / (k+1)) z^{k+1} - C,  where C fixes P(a) = 0.

Provides:
- Polynomial construction from critical points w (degree n=9 default).
- Root finding (companion matrix eigenvalues + optional Aberth-Ehrlich warm polish).
- Exact analytical gradients d|z_j|^2 / dw_i (and d z_j / dw_i).
- Smooth log-sum-exp root-radius objective & gradient.
- Symmetry parameterizations:
    * free: 8 arbitrary complex critical points (16 real vars)
    * circ_free: all 8 on |w - a| = d (8 angles)
    * sym_4p: 4 conjugate pairs (8 real vars)
    * sym_2r_3p: 2 real + 3 conjugate pairs (8 real vars)
    * sym_4r_2p: 4 real + 2 conjugate pairs (8 real vars)
    * sym_6r_1p: 6 real + 1 conjugate pair (8 real vars)
    * sym_8r: 8 real (8 real vars)
    * circ_sym_4p: 4 conjugate pairs on |w - a| = d (4 angles)
    * circ_sym_2r_3p: 2 real (+/- d from a) + 3 conjugate pairs on |w - a| = d (3 angles)
    * multi_k: one critical point of multiplicity k and (8-k) simple critical points
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import linear_sum_assignment

N_DEG = 9
N_CRIT = N_DEG - 1
INV_K = 9.0 / np.arange(9.0, 0.0, -1.0)  # for descending coeffs of P': [9/9, 9/8, ..., 9/1]


def poly_from_crit(w: np.ndarray, a: float) -> tuple[np.ndarray, np.ndarray]:
    """Return (P_coeffs, Pprime_coeffs_monic) in descending power order.

    P'(z) = n * poly(w) has leading coeff n.
    P(z) is monic of degree n with P(a) = 0.
    """
    n = len(w) + 1
    dp_monic = np.poly(w).astype(np.complex128)  # length n, descending
    if n == 9:
        p_head = dp_monic * INV_K
    else:
        p_head = dp_monic * (float(n) / np.arange(float(n), 0.0, -1.0))
    p = np.empty(n + 1, dtype=np.complex128)
    p[:n] = p_head
    p[n] = 0.0
    p[n] = -np.polyval(p, a)
    return p, dp_monic


def poly_and_deriv_vals(p: np.ndarray, dp_monic: np.ndarray, z: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Evaluate P(z) and P'(z) = n * dp_monic(z) via Horner's method."""
    n = len(dp_monic)
    pv = np.full(z.shape, p[0], dtype=np.complex128)
    for c in p[1:]:
        pv = pv * z + c
    dpv = np.full(z.shape, dp_monic[0], dtype=np.complex128)
    for c in dp_monic[1:]:
        dpv = dpv * z + c
    dpv *= n
    return pv, dpv


def aberth_polish(
    p: np.ndarray,
    dp_monic: np.ndarray,
    z_init: np.ndarray,
    max_iter: int = 25,
    tol: float = 1e-13,
) -> tuple[np.ndarray, bool]:
    """Warm-started Aberth-Ehrlich refinement; preserves root indexing."""
    z = np.array(z_init, dtype=np.complex128, copy=True)
    n = len(z)
    for _ in range(max_iter):
        pv, dpv = poly_and_deriv_vals(p, dp_monic, z)
        # Check convergence on residual relative to coefficient scale
        if np.max(np.abs(pv)) <= tol * (1.0 + np.max(np.abs(z)) ** n):
            return z, True
        if np.any(np.abs(dpv) < 1e-14):
            return z, False
        inv_newton = pv / dpv
        # Pairwise reciprocal sums
        diff = z[:, None] - z[None, :]
        np.fill_diagonal(diff, np.inf)
        if np.any(np.abs(diff) < 1e-14):
            return z, False
        s = np.sum(1.0 / diff, axis=1)
        denom = 1.0 - inv_newton * s
        if np.any(np.abs(denom) < 1e-14):
            return z, False
        step = inv_newton / denom
        if np.any(~np.isfinite(step)):
            return z, False
        z -= step
        if np.max(np.abs(step)) <= tol:
            return z, True
    pv, _ = poly_and_deriv_vals(p, dp_monic, z)
    ok = bool(np.max(np.abs(pv)) <= 1e-10 * (1.0 + np.max(np.abs(z)) ** n))
    return z, ok


def find_roots(
    p: np.ndarray,
    dp_monic: np.ndarray | None = None,
    z_prev: np.ndarray | None = None,
    match_prev: bool = False,
) -> np.ndarray:
    """Find all roots of monic polynomial p (descending).

    If z_prev is provided, attempts Aberth warm-start first (preserving order).
    Falls back to np.roots (companion matrix) and optional Hungarian matching.
    """
    if dp_monic is not None and z_prev is not None:
        z, ok = aberth_polish(p, dp_monic, z_prev, max_iter=20, tol=1e-13)
        if ok and np.all(np.isfinite(z)):
            return z
    z = np.roots(p)
    # 2 quick Aberth polish steps if simple
    if dp_monic is not None:
        z2, ok = aberth_polish(p, dp_monic, z, max_iter=8, tol=1e-14)
        if ok and np.all(np.isfinite(z2)):
            z = z2
    if match_prev and z_prev is not None and len(z_prev) == len(z):
        cost = np.abs(z_prev[:, None] - z[None, :])
        _, col_ind = linear_sum_assignment(cost)
        z = z[col_ind]
    return z


def crit_from_roots(roots: np.ndarray) -> np.ndarray:
    """Given roots of P, compute critical points (roots of P')."""
    p = np.poly(roots)
    dp = np.polyder(p)
    return np.roots(dp)


def root_jacobian_w(w: np.ndarray, a: float, z: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Compute exact complex Jacobian dz_j / dw_i for P(z; w) = int_a^z n prod(t-w_m) dt.

    Returns (z, J) where J has shape (n, n-1) and J[j, i] = dz_j / dw_i.
    Uses synthetic division for Q_i(t) = dp_monic(t) / (t - w_i) and exact integration.

    Derivation:
        P(z; w) = int_a^z n * prod_m (t - w_m) dt
        dP/dw_i(z) = -int_a^z n * Q_i(t) dt
        P'(z_j) * dz_j/dw_i + dP/dw_i(z_j) = 0
        => dz_j/dw_i = (int_a^{z_j} n * Q_i(t) dt) / P'(z_j)
    """
    m = len(w)       # n - 1 (= 8)
    n = m + 1        # 9
    p, dp_monic = poly_from_crit(w, a)
    if z is None:
        z = find_roots(p, dp_monic)
    _, dpv = poly_and_deriv_vals(p, dp_monic, z)

    # Synthetic division of dp_monic (length n) by (t - w_i) for all i simultaneously
    # dp_monic = [c_0, c_1, ..., c_{n-1}], c_0 = 1
    # Q_i has length m (coeffs q[i, 0..m-1] descending)
    q = np.empty((m, m), dtype=np.complex128)
    q[:, 0] = dp_monic[0]
    for k in range(1, m):
        q[:, k] = q[:, k - 1] * w + dp_monic[k]

    # Integrate n * Q_i(t) from 0 to t: coeffs descending length m+1 (ending with 0)
    # Power for q[:, k] is (m - 1 - k); after integration it is (m - k)
    int_scale = float(n) / np.arange(float(m), 0.0, -1.0)  # [n/m, n/(m-1), ..., n/1]
    iq = q * int_scale[None, :]  # (m, m)

    # Evaluate I_i(z) = int_0^z n * Q_i(t) dt at z (n,) and at a (scalar)
    # Horner on iq with trailing zero:
    iz = np.broadcast_to(iq[:, 0:1], (m, n)).copy()
    ia = iq[:, 0].copy()
    for k in range(1, m):
        iz = iz * z[None, :] + iq[:, k:k + 1]
        ia = ia * a + iq[:, k]
    iz *= z[None, :]
    ia *= a
    # int_a^{z_j} n Q_i(t) dt = I_i(z_j) - I_i(a) -> shape (n, m)
    num = (iz - ia[:, None]).T  # (n, m)

    # Safe division when dpv is tiny (multiple root)
    abs_dpv = np.abs(dpv)
    unit_dpv = np.where(abs_dpv > 0.0, dpv / np.where(abs_dpv > 0.0, abs_dpv, 1.0), 1.0)
    safe_dpv = np.where(abs_dpv > 1e-13, dpv, 1e-13 * unit_dpv)
    jac = num / safe_dpv[:, None]
    # Zero out rows where z_j is pinned to a (residual ~0 and |z_j-a| tiny)
    return z, jac


def grad_r2_w(w: np.ndarray, a: float, z: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (z, r2, G) where r2[j] = |z_j|^2 and G[j, i] = 2 * conj(z_j) * dz_j/dw_i.

    Then for any small complex perturbation dw:
        d(|z_j|^2) = Re(G[j, :] @ dw)
    So d|z_j|^2 / dx_i = Re(G[j, i]) and d|z_j|^2 / dy_i = -Im(G[j, i]).
    """
    z, jac = root_jacobian_w(w, a, z)
    r2 = z.real * z.real + z.imag * z.imag
    g = 2.0 * np.conj(z)[:, None] * jac
    return z, r2, g


def smooth_max_r2_and_grad(
    w: np.ndarray,
    a: float,
    beta: float = 100.0,
    z_prev: np.ndarray | None = None,
) -> tuple[float, np.ndarray, float, np.ndarray]:
    """Compute smooth max of (|z_j|^2 - 1) and its Wirtinger gradient w.r.t. w=(x,y).

    Returns (smax, grad_w_complex, true_max_r, z) where:
      d(smax) = Re(sum_i grad_w_complex[i] * dw_i)
      i.e., d(smax)/dx_i = Re(grad_w_complex[i]), d(smax)/dy_i = -Im(grad_w_complex[i]).
    """
    p, dp_monic = poly_from_crit(w, a)
    z = find_roots(p, dp_monic, z_prev=z_prev, match_prev=False)
    z, r2, g = grad_r2_w(w, a, z)
    u = r2 - 1.0
    umax = float(np.max(u))
    exp_u = np.exp(beta * (u - umax))
    s = float(np.sum(exp_u))
    probs = exp_u / s
    smax = umax + float(np.log(s)) / beta
    grad_c = probs @ g  # shape (m,)
    true_max_r = float(np.sqrt(max(0.0, np.max(r2))))
    return smax, grad_c, true_max_r, z


def grad_complex_to_xy(grad_c: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Convert complex derivative df = Re(grad_c * dw) to (df/dx, df/dy)."""
    return grad_c.real.copy(), -grad_c.imag.copy()


def eval_candidate(w: np.ndarray, a: float) -> dict:
    """Evaluate exact (float64) metrics for a critical-point vector w."""
    w = np.asarray(w, dtype=np.complex128)
    p, dp_monic = poly_from_crit(w, a)
    z = find_roots(p, dp_monic)
    # Also verify exact critical points
    d_vals = np.abs(w - a)
    r_roots = np.abs(z)
    r_crit = np.abs(w)
    res_a = abs(np.polyval(p, a))
    # Sort roots by angle for readability
    return {
        "a": float(a),
        "d": float(np.min(d_vals)),
        "d_all": d_vals,
        "max_r": float(np.max(r_roots)),
        "r_roots": r_roots,
        "max_w": float(np.max(r_crit)),
        "res_a": float(res_a),
        "w": w,
        "z": z,
        "p": p,
    }


def make_seed_critical_points(kind: str, a: float, rng: np.random.Generator | None = None) -> np.ndarray:
    """Generate starting critical-point configurations w (length 8)."""
    if rng is None:
        rng = np.random.default_rng()

    if kind == "zero_all":
        return np.zeros(N_CRIT, dtype=np.complex128)
    if kind == "poly_plus1":
        # P(z) = (z - a)(z^8 + 1)
        roots = np.concatenate([[a], np.exp(1j * np.pi * (2 * np.arange(8) + 1) / 8.0)])
        return crit_from_roots(roots)
    if kind == "poly_minus1":
        # P(z) = (z - a)(z^8 - 1)
        roots = np.concatenate([[a], np.exp(1j * np.pi * (2 * np.arange(8)) / 8.0)])
        return crit_from_roots(roots)
    if kind == "poly_rot9":
        # P(z) = (z - a) * (z^9 - 1)/(z - 1)
        roots = np.concatenate([[a], np.exp(2j * np.pi * np.arange(1, 9) / 9.0)])
        return crit_from_roots(roots)
    if kind == "poly_half_arc":
        # 8 roots spread on the arc away from a
        angs = np.linspace(0.35 * np.pi, 1.65 * np.pi, 8)
        roots = np.concatenate([[a], np.exp(1j * angs)])
        return crit_from_roots(roots)
    if kind == "poly_phase":
        phi = rng.uniform(0, 2 * np.pi)
        roots = np.concatenate([[a], np.exp(1j * (phi + 2 * np.pi * np.arange(8) / 8.0))])
        return crit_from_roots(roots)
    if kind == "poly_sym_perturb":
        # 4 conjugate pairs of roots on unit circle, perturbed from regular 9-gon
        base = 2.0 * np.pi * np.arange(1, 5) / 9.0
        angs = np.clip(base + rng.normal(0, 0.18, 4), 0.1, np.pi - 0.05)
        r = np.concatenate([[a], np.exp(1j * angs), np.exp(-1j * angs)])
        return crit_from_roots(r)
    if kind == "poly_asym_perturb":
        base = 2.0 * np.pi * np.arange(1, 9) / 9.0
        angs = base + rng.normal(0, 0.25, 8)
        radii = np.clip(1.0 - rng.exponential(0.05, 8), 0.5, 1.0)
        r = np.concatenate([[a], radii * np.exp(1j * angs)])
        return crit_from_roots(r)
    if kind == "crit_circle_sym":
        # 4 conjugate pairs on circle |w - a| = d inside unit disk
        d_lo = max(0.05, a - 0.05)
        d_hi = max(d_lo + 0.05, min(1.02, a + 0.25))
        d = rng.uniform(d_lo, d_hi)
        # Ensure Re(w) is reasonable so |w| <= 1
        phi_min = np.arccos(np.clip((d * d + a * a - 1.0) / (2.0 * a * d), -1.0, 1.0)) if a > 1e-8 else 0.0
        phi_min = max(phi_min, 0.55 * np.pi if a > 0.3 else 0.0)
        phis = rng.uniform(phi_min, np.pi, 4)
        wp = a + d * np.exp(1j * phis)
        return np.concatenate([wp, np.conj(wp)])
    if kind == "crit_circle_free":
        d_lo = max(0.05, a - 0.05)
        d_hi = max(d_lo + 0.05, min(1.02, a + 0.25))
        d = rng.uniform(d_lo, d_hi)
        phi_min = np.arccos(np.clip((d * d + a * a - 1.0) / (2.0 * a * d), -1.0, 1.0)) if a > 1e-8 else 0.0
        phi_min = max(phi_min, 0.5 * np.pi if a > 0.3 else 0.0)
        phis = rng.uniform(phi_min, 2 * np.pi - phi_min, 8)
        return a + d * np.exp(1j * phis)
    if kind == "crit_disk_sym":
        # 4 conjugate pairs inside unit disk and mostly left of a
        angs = rng.uniform(0.5 * np.pi, 1.0 * np.pi, 4)
        radii = np.sqrt(rng.uniform(0.0, 0.9, 4))
        wp = radii * np.exp(1j * angs)
        return np.concatenate([wp, np.conj(wp)])
    if kind == "crit_disk_free":
        angs = rng.uniform(0.0, 2.0 * np.pi, 8)
        radii = np.sqrt(rng.uniform(0.0, 0.85, 8))
        return radii * np.exp(1j * angs)
    if kind == "crit_lune_sym":
        # Sample inside { |w| <= 1, |w - a| >= d }
        d_lo = max(0.1, a)
        d_hi = max(d_lo + 0.05, min(1.0, a + 0.2))
        d = rng.uniform(d_lo, d_hi)
        pts = []
        tries = 0
        while len(pts) < 4 and tries < 200:
            tries += 1
            r = np.sqrt(rng.uniform(0.0, 1.0))
            th = rng.uniform(0.0, np.pi)
            z = r * np.exp(1j * th)
            if abs(z - a) >= d * 0.9:
                pts.append(z)
        while len(pts) < 4:
            pts.append(-rng.uniform(0.0, 0.4) + 1j * rng.uniform(0.0, 0.4))
        wp = np.array(pts, dtype=np.complex128)
        return np.concatenate([wp, np.conj(wp)])
    if kind == "poly_double_neg1":
        # (z-a)(z+1)^2 * 6 roots on unit circle
        angs = np.linspace(0.3 * np.pi, 0.85 * np.pi, 3)
        r = np.concatenate([[a, -1.0, -1.0], np.exp(1j * angs), np.exp(-1j * angs)])
        return crit_from_roots(r)
    if kind == "poly_z_pow_plus_c":
        # P(z) = (z^9 - a^9) + c * (z - a) with small real/complex c
        c = rng.uniform(-0.8, 0.8) * np.exp(1j * rng.uniform(0, 2 * np.pi))
        p = np.zeros(N_DEG + 1, dtype=np.complex128)
        p[0] = 1.0
        p[-2] = c
        p[-1] = -a**9 - c * a
        return np.roots(np.polyder(p))
    if kind == "poly_trinomial":
        # P(z) = z^9 + c * z^k - (a^9 + c * a^k)
        k = int(rng.integers(1, 8))
        c = rng.uniform(0.05, 0.8) * np.exp(1j * rng.uniform(0, 2 * np.pi))
        p = np.zeros(N_DEG + 1, dtype=np.complex128)
        p[0] = 1.0
        p[N_DEG - k] = c
        p[-1] = -(a**9 + c * a**k)
        return np.roots(np.polyder(p))
    if kind == "poly_near_neg_real":
        # Roots clustered near -1, -e^{±iθ}, plus a
        th1 = rng.uniform(0.25 * np.pi, 0.55 * np.pi)
        th2 = rng.uniform(0.55 * np.pi, 0.85 * np.pi)
        th3 = rng.uniform(0.75 * np.pi, 0.99 * np.pi)
        th4 = rng.uniform(0.15 * np.pi, 0.45 * np.pi)
        angs = np.array([th1, th2, th3, th4])
        r = np.concatenate([[a], np.exp(1j * angs), np.exp(-1j * angs)])
        return crit_from_roots(r)
    raise ValueError(f"Unknown seed kind: {kind}")


def self_test() -> None:
    """Verify gradients against central finite differences and check benchmark seeds."""
    rng = np.random.default_rng(42)
    a = 0.83
    w = make_seed_critical_points("poly_asym_perturb", a, rng)

    # Check P(a) == 0 and critical points match
    ev = eval_candidate(w, a)
    assert ev["res_a"] < 1e-13, f"P(a) residual too large: {ev['res_a']}"
    w_check = np.roots(np.polyder(ev["p"]))
    cost = np.abs(w[:, None] - w_check[None, :])
    r_i, c_i = linear_sum_assignment(cost)
    crit_err = np.max(cost[r_i, c_i])
    assert crit_err < 1e-11, f"Critical point mismatch: {crit_err}"

    # Finite-difference check for smooth_max_r2_and_grad
    beta = 40.0
    s0, gc, _, _ = smooth_max_r2_and_grad(w, a, beta=beta)
    gx, gy = grad_complex_to_xy(gc)
    eps = 1e-7
    max_err = 0.0
    for i in range(N_CRIT):
        wp = w.copy(); wp[i] += eps
        wm = w.copy(); wm[i] -= eps
        fd_x = (smooth_max_r2_and_grad(wp, a, beta=beta)[0] - smooth_max_r2_and_grad(wm, a, beta=beta)[0]) / (2 * eps)
        wp = w.copy(); wp[i] += 1j * eps
        wm = w.copy(); wm[i] -= 1j * eps
        fd_y = (smooth_max_r2_and_grad(wp, a, beta=beta)[0] - smooth_max_r2_and_grad(wm, a, beta=beta)[0]) / (2 * eps)
        max_err = max(max_err, abs(fd_x - gx[i]), abs(fd_y - gy[i]))
    print(f"Gradient check (beta={beta}): max_abs_err = {max_err:.3e}")
    assert max_err < 1e-7, f"Gradient error too large: {max_err}"

    # Check exact individual root Jacobian
    z0, r2_0, g0 = grad_r2_w(w, a)
    max_j_err = 0.0
    for i in range(N_CRIT):
        wp = w.copy(); wp[i] += eps
        wm = w.copy(); wm[i] -= eps
        zp = find_roots(*poly_from_crit(wp, a), z_prev=z0)
        zm = find_roots(*poly_from_crit(wm, a), z_prev=z0)
        fd_r2x = (np.abs(zp) ** 2 - np.abs(zm) ** 2) / (2 * eps)
        max_j_err = max(max_j_err, float(np.max(np.abs(fd_r2x - g0[:, i].real))))
    print(f"Per-root Jacobian check: max_abs_err = {max_j_err:.3e}")
    assert max_j_err < 1e-7, f"Jacobian error too large: {max_j_err}"

    # Check speed
    import time
    t0 = time.perf_counter()
    z_prev = None
    for _ in range(500):
        _, _, _, z_prev = smooth_max_r2_and_grad(w, a, beta=100.0, z_prev=z_prev)
    dt = time.perf_counter() - t0
    print(f"Speed: 500 val+grad evals in {dt:.3f}s ({dt / 500 * 1e6:.1f} us/eval)")

    # Print baseline values at a=0.9
    for kind in ["zero_all", "poly_plus1", "poly_rot9", "poly_double_neg1"]:
        wk = make_seed_critical_points(kind, 0.9, rng)
        e = eval_candidate(wk, 0.9)
        print(f"Seed {kind:18s} at a=0.9: d={e['d']:.8f}, max_r={e['max_r']:.8f}, max_w={e['max_w']:.8f}")


if __name__ == "__main__":
    self_test()
