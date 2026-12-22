"""Optimization routines for Sendov n=9 in critical-point parametrization.

Implements:
1. Parameterizations (free, sym_4p, sym_2r_3p, sym_4r_2p, sym_6r_1p, sym_8r,
   circ_free, circ_sym_4p, polar_free, polar_sym_4p, multi_k_free, multi_k_sym).
2. Fixed-d feasibility solver using exact box-bounded polar L-BFGS-B with
   beta-continuation on smooth max(|z_j|^2 - 1), plus bisection on d.
3. Exact active-set epigraph SLSQP solver maximizing d subject to
   |w_i - a|^2 >= d^2, |w_i|^2 <= 1, and |z_j|^2 <= 1 - margin, with exact
   analytical Jacobians and Aberth/Hungarian root tracking.
4. Direct smooth penalty solver (maximizing d - lambda * max(0, max|z_j|^2 - 1))
   for rapid global basin discovery.
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import minimize

from core import (
    N_CRIT,
    N_DEG,
    eval_candidate,
    find_roots,
    grad_complex_to_xy,
    grad_r2_w,
    poly_from_crit,
    smooth_max_r2_and_grad,
)


def _pullback_free(gc: np.ndarray) -> np.ndarray:
    gx, gy = grad_complex_to_xy(gc)
    return np.concatenate([gx, gy])


def _unpack_free(th: np.ndarray) -> np.ndarray:
    return th[:8] + 1j * th[8:]


def _pack_free(w: np.ndarray) -> np.ndarray:
    return np.concatenate([w.real, w.imag])


def _unpack_sym_4p(th: np.ndarray) -> np.ndarray:
    wp = th[:4] + 1j * th[4:8]
    return np.concatenate([wp, np.conj(wp)])


def _pullback_sym_4p(gc: np.ndarray) -> np.ndarray:
    # w_k = x_k + i y_k, w_{k+4} = x_k - i y_k
    # d(f) = Re(gc[k] (dx+idy) + gc[k+4] (dx-idy))
    #      = Re(gc[k] + gc[k+4]) dx + (-Im(gc[k] - gc[k+4])) dy
    g_sum = gc[:4] + gc[4:]
    g_diff = gc[:4] - gc[4:]
    return np.concatenate([g_sum.real, -g_diff.imag])


def _pack_sym_4p(w: np.ndarray) -> np.ndarray:
    # Take the 4 points with largest imag (or fold to upper half plane)
    idx = np.argsort(-w.imag)[:4]
    wp = w[idx].copy()
    wp.imag = np.abs(wp.imag)
    return np.concatenate([wp.real, wp.imag])


def _make_sym_mixed(n_real: int):
    n_pairs = (N_CRIT - n_real) // 2
    assert n_real + 2 * n_pairs == N_CRIT

    def unpack(th: np.ndarray) -> np.ndarray:
        reals = th[:n_real].astype(np.complex128)
        if n_pairs == 0:
            return reals
        px = th[n_real:n_real + n_pairs]
        py = th[n_real + n_pairs:]
        wp = px + 1j * py
        return np.concatenate([reals, wp, np.conj(wp)])

    def pullback(gc: np.ndarray) -> np.ndarray:
        out = [gc[:n_real].real]
        if n_pairs > 0:
            g1 = gc[n_real:n_real + n_pairs]
            g2 = gc[n_real + n_pairs:]
            out.append((g1 + g2).real)
            out.append(-(g1 - g2).imag)
        return np.concatenate(out)

    def pack(w: np.ndarray) -> np.ndarray:
        # Pick n_real with smallest |Im| as real, pair the rest by upper half
        order = np.argsort(np.abs(w.imag))
        reals = w[order[:n_real]].real
        rest = w[order[n_real:]]
        if n_pairs == 0:
            return reals
        idx = np.argsort(-rest.imag)[:n_pairs]
        wp = rest[idx].copy()
        wp.imag = np.abs(wp.imag)
        return np.concatenate([reals, wp.real, wp.imag])

    return unpack, pullback, pack


_SYM_MIXED = {
    "sym_8r": _make_sym_mixed(8),
    "sym_6r_1p": _make_sym_mixed(6),
    "sym_4r_2p": _make_sym_mixed(4),
    "sym_2r_3p": _make_sym_mixed(2),
}


def _make_multi_free(mult: int):
    # w[0..mult-1] coincide at c0; rest are distinct
    n_rest = N_CRIT - mult
    n_u = 1 + n_rest

    def unpack(th: np.ndarray) -> np.ndarray:
        u = th[:n_u] + 1j * th[n_u:]
        return np.concatenate([np.full(mult, u[0]), u[1:]])

    def pullback(gc: np.ndarray) -> np.ndarray:
        gu = np.empty(n_u, dtype=np.complex128)
        gu[0] = np.sum(gc[:mult])
        gu[1:] = gc[mult:]
        return np.concatenate([gu.real, -gu.imag])

    def pack(w: np.ndarray) -> np.ndarray:
        # Cluster closest mult points together
        dists = np.abs(w[:, None] - w[None, :])
        s = np.sort(dists, axis=1)[:, :mult].sum(axis=1)
        c_idx = int(np.argmin(s))
        cl = np.argsort(dists[c_idx])
        c0 = np.mean(w[cl[:mult]])
        rest = w[cl[mult:]]
        u = np.concatenate([[c0], rest])
        return np.concatenate([u.real, u.imag])

    return unpack, pullback, pack


def _unpack_w(mode: str, th: np.ndarray, a: float, d_fixed: float = 0.0) -> np.ndarray:
    if mode == "free":
        return _unpack_free(th)
    if mode == "sym_4p":
        return _unpack_sym_4p(th)
    if mode in _SYM_MIXED:
        return _SYM_MIXED[mode][0](th)
    if mode == "circ_free":
        return a + d_fixed * np.exp(1j * th)
    if mode == "circ_sym_4p":
        wp = a + d_fixed * np.exp(1j * th)
        return np.concatenate([wp, np.conj(wp)])
    if mode == "polar_free":
        r = th[:8]; phi = th[8:]
        return a + r * np.exp(1j * phi)
    if mode == "polar_sym_4p":
        r = th[:4]; phi = th[4:8]
        wp = a + r * np.exp(1j * phi)
        return np.concatenate([wp, np.conj(wp)])
    if mode.startswith("multi_") and mode.endswith("_free"):
        k = int(mode.split("_")[1])
        return _make_multi_free(k)[0](th)
    raise ValueError(f"Unknown mode: {mode}")


def _pullback_w(mode: str, gc: np.ndarray, th: np.ndarray, d_fixed: float = 0.0) -> np.ndarray:
    if mode == "free":
        return _pullback_free(gc)
    if mode == "sym_4p":
        return _pullback_sym_4p(gc)
    if mode in _SYM_MIXED:
        return _SYM_MIXED[mode][1](gc)
    if mode == "circ_free":
        # w_i = a + d * exp(i * th_i), dw_i = i * d * exp(i * th_i) dth_i
        dw = 1j * d_fixed * np.exp(1j * th)
        return (gc * dw).real
    if mode == "circ_sym_4p":
        # wp = a + d e^{i th}, conj(wp) = a + d e^{-i th}
        dw1 = 1j * d_fixed * np.exp(1j * th)
        dw2 = -1j * d_fixed * np.exp(-1j * th)
        return (gc[:4] * dw1 + gc[4:] * dw2).real
    if mode == "polar_free":
        r = th[:8]; phi = th[8:]
        e = np.exp(1j * phi)
        gr = (gc * e).real
        gphi = (gc * (1j * r * e)).real
        return np.concatenate([gr, gphi])
    if mode == "polar_sym_4p":
        r = th[:4]; phi = th[4:8]
        e = np.exp(1j * phi)
        ec = np.conj(e)
        gr = (gc[:4] * e + gc[4:] * ec).real
        gphi = (gc[:4] * (1j * r * e) + gc[4:] * (-1j * r * ec)).real
        return np.concatenate([gr, gphi])
    if mode.startswith("multi_") and mode.endswith("_free"):
        k = int(mode.split("_")[1])
        return _make_multi_free(k)[1](gc)
    raise ValueError(f"Unknown mode: {mode}")


def _pack_w(mode: str, w: np.ndarray, a: float) -> np.ndarray:
    if mode == "free":
        return _pack_free(w)
    if mode == "sym_4p":
        return _pack_sym_4p(w)
    if mode in _SYM_MIXED:
        return _SYM_MIXED[mode][2](w)
    if mode == "circ_free":
        return np.angle(w - a)
    if mode == "circ_sym_4p":
        idx = np.argsort(-w.imag)[:4]
        wp = w[idx].copy()
        wp.imag = np.abs(wp.imag)
        return np.angle(wp - a)
    if mode == "polar_free":
        diff = w - a
        return np.concatenate([np.abs(diff), np.angle(diff)])
    if mode == "polar_sym_4p":
        idx = np.argsort(-w.imag)[:4]
        wp = w[idx].copy()
        wp.imag = np.abs(wp.imag)
        diff = wp - a
        return np.concatenate([np.abs(diff), np.angle(diff)])
    if mode.startswith("multi_") and mode.endswith("_free"):
        k = int(mode.split("_")[1])
        return _make_multi_free(k)[2](w)
    raise ValueError(f"Unknown mode: {mode}")


def _unique_w_indices(mode: str) -> int:
    if mode in ("free", "polar_free", "circ_free"):
        return 8
    if mode in ("sym_4p", "polar_sym_4p", "circ_sym_4p"):
        return 4
    if mode == "sym_8r":
        return 8
    if mode == "sym_6r_1p":
        return 7
    if mode == "sym_4r_2p":
        return 6
    if mode == "sym_2r_3p":
        return 5
    if mode.startswith("multi_") and mode.endswith("_free"):
        k = int(mode.split("_")[1])
        return 9 - k
    return 8


def minimize_max_r_fixed_d(
    a: float,
    d: float,
    w_init: np.ndarray,
    mode: str = "polar_free",
    betas: tuple[float, ...] = (40.0, 200.0, 1000.0, 5000.0),
    maxiter_each: int = 80,
) -> dict:
    """Minimize max_j |z_j| subject to |w_i - a| >= d using L-BFGS-B + beta continuation.

    Supports modes: polar_free, polar_sym_4p, circ_free, circ_sym_4p.
    """
    th = _pack_w(mode, w_init, a)
    if mode == "polar_free":
        r_init = np.maximum(th[:8], d)
        th = np.concatenate([r_init, th[8:]])
        bounds = [(d, 2.05)] * 8 + [(None, None)] * 8
    elif mode == "polar_sym_4p":
        r_init = np.maximum(th[:4], d)
        phi_init = np.clip(np.abs(th[4:8]), 0.0, np.pi)
        th = np.concatenate([r_init, phi_init])
        bounds = [(d, 2.05)] * 4 + [(0.0, np.pi)] * 4
    elif mode == "circ_free":
        bounds = [(None, None)] * 8
    elif mode == "circ_sym_4p":
        th = np.clip(np.abs(th), 0.0, np.pi)
        bounds = [(0.0, np.pi)] * 4
    else:
        raise ValueError(f"Unsupported fixed-d mode: {mode}")

    state: dict = {"z": None}
    for beta in betas:
        def fun(x: np.ndarray) -> tuple[float, np.ndarray]:
            w = _unpack_w(mode, x, a, d_fixed=d)
            smax, gc, _, z = smooth_max_r2_and_grad(w, a, beta=beta, z_prev=state["z"])
            state["z"] = z
            g = _pullback_w(mode, gc, x, d_fixed=d)
            if not np.isfinite(smax) or not np.all(np.isfinite(g)):
                return 1e6, np.zeros_like(x)
            return smax, g

        res = minimize(
            fun,
            th,
            jac=True,
            method="L-BFGS-B",
            bounds=bounds,
            options={"maxiter": maxiter_each, "ftol": 1e-14, "gtol": 1e-11},
        )
        th = res.x

    w_out = _unpack_w(mode, th, a, d_fixed=d)
    return eval_candidate(w_out, a)


def polish_slsqp(
    a: float,
    w_init: np.ndarray,
    mode: str = "free",
    margin: float = 0.0,
    maxiter: int = 200,
    ftol: float = 1e-12,
    use_root_margin_on_w: bool = True,
) -> dict:
    """Exact active-set SLSQP maximizing d subject to:
        |w_i - a|^2 - d^2 >= 0
        (1 - |w_i|^2 >= 0)
        (1 - margin)^2 - |z_j(w)|^2 >= 0  for all j = 0..8
    Uses exact analytical Jacobians with Aberth+Hungarian root tracking.
    """
    is_circ = mode in ("circ_free", "circ_sym_4p")
    is_polar = mode in ("polar_free", "polar_sym_4p")
    target_r2 = (1.0 - margin) ** 2

    th0 = _pack_w(mode, w_init, a)
    d0 = float(np.min(np.abs(w_init - a)))
    d0 = max(min(d0, 1.5), 1e-4)

    if is_polar:
        m = 8 if mode == "polar_free" else 4
        r0 = np.maximum(th0[:m], d0)
        phi0 = th0[m:]
        if mode == "polar_sym_4p":
            phi0 = np.clip(np.abs(phi0), 0.0, np.pi)
        th0 = np.concatenate([r0, phi0])

    x0 = np.concatenate([[d0], th0])
    n_x = len(x0)

    # Cache polynomial/roots/jacobian for repeated calls at the same x
    cache: dict = {"x": None, "z_prev": None, "w": None, "z": None, "r2": None, "G": None}

    def _eval(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        if cache["x"] is not None and np.array_equal(x, cache["x"]):
            return cache["w"], cache["z"], cache["r2"], cache["G"]
        d = float(x[0])
        th = x[1:]
        w = _unpack_w(mode, th, a, d_fixed=d)
        p, dp = poly_from_crit(w, a)
        z = find_roots(p, dp, z_prev=cache["z_prev"], match_prev=True)
        z, r2, g = grad_r2_w(w, a, z)
        cache["x"] = x.copy()
        cache["z_prev"] = z.copy()
        cache["w"] = w
        cache["z"] = z
        cache["r2"] = r2
        cache["G"] = g
        return w, z, r2, g

    def obj(x: np.ndarray) -> float:
        return -float(x[0])

    def obj_jac(x: np.ndarray) -> np.ndarray:
        g = np.zeros(n_x, dtype=np.float64)
        g[0] = -1.0
        return g

    # Bounds
    bounds: list[tuple[float | None, float | None]] = [(0.0, 1.8)]
    if mode == "polar_free":
        bounds += [(0.0, 2.05)] * 8 + [(None, None)] * 8
    elif mode == "polar_sym_4p":
        bounds += [(0.0, 2.05)] * 4 + [(0.0, np.pi)] * 4
    elif mode == "circ_sym_4p":
        bounds += [(0.0, np.pi)] * 4
    elif mode == "circ_free":
        bounds += [(None, None)] * 8
    elif mode == "sym_4p":
        bounds += [(-1.2, 1.2)] * 4 + [(0.0, 1.2)] * 4
    elif mode in _SYM_MIXED:
        nr = {"sym_8r": 8, "sym_6r_1p": 6, "sym_4r_2p": 4, "sym_2r_3p": 2}[mode]
        np_ = (8 - nr) // 2
        bounds += [(-1.2, 1.2)] * (nr + np_) + [(0.0, 1.2)] * np_
    elif mode == "free":
        bounds += [(-1.2, 1.2)] * 16
    elif mode.startswith("multi_") and mode.endswith("_free"):
        k = int(mode.split("_")[1])
        m = 9 - k
        bounds += [(-1.2, 1.2)] * (2 * m)
    else:
        bounds += [(None, None)] * (n_x - 1)

    constraints = []

    # 1. Root unit-disk constraints: target_r2 - |z_j|^2 >= 0
    def c_roots(x: np.ndarray) -> np.ndarray:
        _, _, r2, _ = _eval(x)
        if not np.all(np.isfinite(r2)):
            return np.full(N_DEG, -10.0)
        return target_r2 - r2

    def c_roots_jac(x: np.ndarray) -> np.ndarray:
        d = float(x[0])
        th = x[1:]
        _, _, _, g = _eval(x)
        jac = np.zeros((N_DEG, n_x), dtype=np.float64)
        if not np.all(np.isfinite(g)):
            return jac
        for j in range(N_DEG):
            if is_circ:
                e = np.exp(1j * th)
                if mode == "circ_free":
                    jac[j, 0] = -float(np.sum((g[j] * e).real))
                    jac[j, 1:] = -_pullback_w(mode, g[j], th, d_fixed=d)
                else:
                    ec = np.conj(e)
                    jac[j, 0] = -float(np.sum((g[j, :4] * e + g[j, 4:] * ec).real))
                    jac[j, 1:] = -_pullback_w(mode, g[j], th, d_fixed=d)
            else:
                jac[j, 1:] = -_pullback_w(mode, g[j], th, d_fixed=d)
        np.nan_to_num(jac, copy=False, nan=0.0, posinf=0.0, neginf=0.0)
        return jac

    constraints.append({"type": "ineq", "fun": c_roots, "jac": c_roots_jac})

    # 2. Critical-point distance constraints: |w_i - a|^2 - d^2 >= 0 (skip for circ_*)
    if not is_circ:
        n_uniq = _unique_w_indices(mode)

        def c_dist(x: np.ndarray) -> np.ndarray:
            d = float(x[0])
            th = x[1:]
            if is_polar:
                return th[:n_uniq] - d
            w = _unpack_w(mode, th, a)
            diff = w[:n_uniq] - a
            return (diff.real**2 + diff.imag**2) - d * d

        def c_dist_jac(x: np.ndarray) -> np.ndarray:
            d = float(x[0])
            th = x[1:]
            jac = np.zeros((n_uniq, n_x), dtype=np.float64)
            if is_polar:
                jac[:, 0] = -1.0
                for i in range(n_uniq):
                    jac[i, 1 + i] = 1.0
                return jac
            w = _unpack_w(mode, th, a)
            for i in range(n_uniq):
                jac[i, 0] = -2.0 * d
                # d(|w_i - a|^2) = Re(2 * conj(w_i - a) * dw_i)
                gc = np.zeros(N_CRIT, dtype=np.complex128)
                if mode == "free":
                    gc[i] = 2.0 * np.conj(w[i] - a)
                elif mode == "sym_4p":
                    gc[i] = 2.0 * np.conj(w[i] - a)
                elif mode in _SYM_MIXED:
                    nr = {"sym_8r": 8, "sym_6r_1p": 6, "sym_4r_2p": 4, "sym_2r_3p": 2}[mode]
                    if i < nr:
                        gc[i] = 2.0 * np.conj(w[i] - a)
                    else:
                        gc[i] = 2.0 * np.conj(w[i] - a)
                elif mode.startswith("multi_") and mode.endswith("_free"):
                    k = int(mode.split("_")[1])
                    if i == 0:
                        gc[0] = 2.0 * np.conj(w[0] - a)
                    else:
                        gc[k - 1 + i] = 2.0 * np.conj(w[k - 1 + i] - a)
                jac[i, 1:] = _pullback_w(mode, gc, th, d_fixed=d)
            return jac

        constraints.append({"type": "ineq", "fun": c_dist, "jac": c_dist_jac})

    # 3. Optional Gauss-Lucas critical-point unit-disk constraint: 1 - |w_i|^2 >= 0
    if use_root_margin_on_w:
        n_uniq = _unique_w_indices(mode)

        def c_gl(x: np.ndarray) -> np.ndarray:
            d = float(x[0])
            th = x[1:]
            w = _unpack_w(mode, th, a, d_fixed=d)
            return 1.0 - (w[:n_uniq].real**2 + w[:n_uniq].imag**2)

        def c_gl_jac(x: np.ndarray) -> np.ndarray:
            d = float(x[0])
            th = x[1:]
            w = _unpack_w(mode, th, a, d_fixed=d)
            jac = np.zeros((n_uniq, n_x), dtype=np.float64)
            for i in range(n_uniq):
                gc = np.zeros(N_CRIT, dtype=np.complex128)
                if mode == "sym_4p":
                    gc[i] = -2.0 * np.conj(w[i])
                elif mode == "circ_sym_4p":
                    gc[i] = -2.0 * np.conj(w[i])
                elif mode == "polar_sym_4p":
                    gc[i] = -2.0 * np.conj(w[i])
                elif mode.startswith("multi_") and mode.endswith("_free"):
                    k = int(mode.split("_")[1])
                    idx = 0 if i == 0 else (k - 1 + i)
                    gc[idx] = -2.0 * np.conj(w[idx])
                else:
                    gc[i] = -2.0 * np.conj(w[i])
                if is_circ:
                    e = np.exp(1j * th)
                    if mode == "circ_free":
                        jac[i, 0] = float((gc[i] * e[i]).real)
                    else:
                        jac[i, 0] = float((gc[i] * e[i]).real)
                jac[i, 1:] = _pullback_w(mode, gc, th, d_fixed=d)
            return jac

        constraints.append({"type": "ineq", "fun": c_gl, "jac": c_gl_jac})

    res = minimize(
        obj,
        x0,
        jac=obj_jac,
        method="SLSQP",
        bounds=bounds,
        constraints=constraints,
        options={"maxiter": maxiter, "ftol": ftol, "disp": False},
    )

    d_out = float(res.x[0])
    w_out = _unpack_w(mode, res.x[1:], a, d_fixed=d_out)
    ev = eval_candidate(w_out, a)
    ev["slsqp_success"] = bool(res.success)
    ev["slsqp_msg"] = str(res.message)
    ev["slsqp_nit"] = int(res.nit)
    ev["mode"] = mode
    return ev


def bisection_max_d(
    a: float,
    w_init: np.ndarray,
    mode: str = "polar_free",
    d_low: float | None = None,
    d_high: float = 1.05,
    n_iter: int = 16,
    tol_r: float = 1e-7,
) -> dict:
    """Find largest d where min_{|w_i-a|>=d} max_j |z_j| <= 1 + tol_r via bisection + warm-start."""
    ev0 = minimize_max_r_fixed_d(a, max(0.2, a if d_low is None else d_low), w_init, mode=mode,
                                  betas=(40.0, 200.0, 1000.0), maxiter_each=60)
    if d_low is None:
        d_low = max(0.05, a - 0.05)

    best_ev = ev0 if ev0["max_r"] <= 1.0 + tol_r else eval_candidate(np.zeros(N_CRIT, dtype=np.complex128), a)
    lo = float(d_low)
    hi = float(d_high)
    w_curr = ev0["w"]

    # First bracket upper bound quickly if lo is feasible
    if ev0["max_r"] <= 1.0 + tol_r:
        lo = max(lo, ev0["d"])
    else:
        # Shrink lo until feasible
        for _ in range(8):
            lo *= 0.85
            ev_t = minimize_max_r_fixed_d(a, lo, w_curr, mode=mode, betas=(60.0, 400.0), maxiter_each=60)
            if ev_t["max_r"] <= 1.0 + tol_r:
                best_ev = ev_t
                w_curr = ev_t["w"]
                break

    for _ in range(n_iter):
        if hi - lo < 1e-6:
            break
        mid = 0.5 * (lo + hi)
        ev_m = minimize_max_r_fixed_d(
            a, mid, w_curr, mode=mode, betas=(60.0, 300.0, 1500.0, 5000.0), maxiter_each=70
        )
        if ev_m["max_r"] <= 1.0 + tol_r:
            lo = mid
            best_ev = ev_m
            w_curr = ev_m["w"]
        else:
            hi = mid
    return best_ev


def _self_test() -> None:
    import time
    rng = np.random.default_rng(7)
    from core import make_seed_critical_points

    for a in [0.7, 0.85, 0.9, 0.95, 0.99]:
        t0 = time.perf_counter()
        best = None
        for seed_kind in ["zero_all", "poly_plus1", "poly_rot9", "crit_circle_sym"]:
            w0 = make_seed_critical_points(seed_kind, a, rng)
            ev1 = bisection_max_d(a, w0, mode="polar_sym_4p", d_low=max(0.5, a - 0.02), d_high=1.02, n_iter=12)
            ev2 = polish_slsqp(a, ev1["w"], mode="sym_4p", maxiter=150)
            ev3 = polish_slsqp(a, ev2["w"], mode="free", maxiter=150)
            for ev in (ev1, ev2, ev3):
                if ev["max_r"] <= 1.0 + 1e-8:
                    if best is None or ev["d"] > best["d"]:
                        best = ev
        dt = time.perf_counter() - t0
        if best is not None:
            print(f"a={a:.2f} | d={best['d']:.10f} | 1-d={1-best['d']:.3e} | max_r={best['max_r']:.12f} | mode={best.get('mode','bis')} | {dt:.2f}s")
        else:
            print(f"a={a:.2f} | NO FEASIBLE | {dt:.2f}s")


if __name__ == "__main__":
    _self_test()
