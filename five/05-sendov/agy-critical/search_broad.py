"""Stage 1: Broad multi-start search for Sendov n=9 via critical-point parametrization.

Runs across a dense grid of a in [0.60, 0.999999] (plus [0.0, 0.2, 0.4, 0.5] context),
testing:
- conjugate-symmetric families: sym_4p, sym_2r_3p, sym_4r_2p, sym_6r_1p, sym_8r
- critical-points-on-circle: circ_sym_4p, circ_free
- free 16-DOF: free, polar_free
- high-multiplicity critical points: multi_k_free (k = 2..8)
- regular polygon perturbations & direct circle/lune/disk seeds

Uses at most 2 worker processes (--workers 2).
Saves top distinct local optima per a to results/stage1_broad.json.
"""

from __future__ import annotations

import argparse
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from core import N_CRIT, eval_candidate, make_seed_critical_points
from optimizers import bisection_max_d, minimize_max_r_fixed_d, polish_slsqp

A_GRID = [
    0.0, 0.2, 0.4, 0.5,
    0.60, 0.65, 0.70, 0.75, 0.78, 0.80, 0.82, 0.84, 0.86, 0.88,
    0.90, 0.91, 0.92, 0.93, 0.94, 0.95, 0.96, 0.97, 0.975, 0.98, 0.985,
    0.99, 0.992, 0.995, 0.997, 0.998, 0.999, 0.9995, 0.9999, 0.99999, 0.999999,
]

FEAS_TOL = 1e-9


def _poly_signature(p: np.ndarray) -> np.ndarray:
    """Canonical signature invariant to complex conjugation (compare p and conj(p))."""
    return np.concatenate([p.real, p.imag])


def _is_distinct(cand: dict, existing: list[dict], tol: float = 1e-3) -> bool:
    p = cand["p"]
    pc = np.conj(p)
    for e in existing:
        pe = e["p"]
        if np.max(np.abs(p - pe)) < tol or np.max(np.abs(pc - pe)) < tol:
            return False
    return True


def _insert_top(pool: list[dict], cand: dict, max_keep: int = 8, tol: float = 1e-3) -> None:
    if cand["max_r"] > 1.0 + FEAS_TOL:
        return
    if not np.isfinite(cand["d"]) or not np.isfinite(cand["max_r"]):
        return
    if cand["max_w"] > 1.0 + 1e-6:
        return
    p = cand["p"]
    pc = np.conj(p)
    for i, e in enumerate(pool):
        pe = e["p"]
        if np.max(np.abs(p - pe)) < tol or np.max(np.abs(pc - pe)) < tol:
            if cand["d"] > e["d"]:
                pool[i] = cand
            pool.sort(key=lambda x: -x["d"])
            return
    pool.append(cand)
    pool.sort(key=lambda x: -x["d"])
    if len(pool) > max_keep:
        del pool[max_keep:]


def _strict_repolish(a: float, w: np.ndarray, mode: str) -> dict | None:
    """Polish with slight margin and then exact margin=0 to ensure feasibility."""
    ev = polish_slsqp(a, w, mode=mode, margin=1e-11, maxiter=200, ftol=1e-13)
    if ev["max_r"] <= 1.0 + FEAS_TOL:
        return ev
    ev2 = polish_slsqp(a, w, mode=mode, margin=1e-9, maxiter=200, ftol=1e-12)
    if ev2["max_r"] <= 1.0 + FEAS_TOL:
        return ev2
    return None


def _run_one_a(args: tuple[float, int, int, int]) -> dict:
    a, n_sym, n_free, seed_base = args
    t0 = time.perf_counter()
    rng = np.random.default_rng(seed_base)
    pool: list[dict] = []

    # Baseline: z^9 - a^9
    ev0 = eval_candidate(np.zeros(N_CRIT, dtype=np.complex128), a)
    ev0["family"] = "zero_all"
    ev0["mode"] = "baseline"
    _insert_top(pool, ev0)

    det_seeds = ["zero_all", "poly_plus1", "poly_minus1", "poly_rot9", "poly_half_arc", "poly_double_neg1"]
    rand_sym_seeds = [
        "poly_sym_perturb", "crit_circle_sym", "crit_disk_sym",
        "crit_lune_sym", "poly_near_neg_real", "poly_z_pow_plus_c", "poly_trinomial",
    ]
    rand_free_seeds = [
        "poly_phase", "poly_asym_perturb", "crit_circle_free",
        "crit_disk_free", "poly_z_pow_plus_c", "poly_trinomial",
    ]

    def try_candidate(w0: np.ndarray, mode: str, family: str, use_bisection: bool = False) -> None:
        try:
            if not np.all(np.isfinite(w0)) or np.max(np.abs(w0)) > 1.5:
                return
            if use_bisection:
                bmode = "polar_sym_4p" if "sym" in mode else "polar_free"
                if mode == "circ_sym_4p":
                    bmode = "circ_sym_4p"
                elif mode == "circ_free":
                    bmode = "circ_free"
                ev_b = bisection_max_d(
                    a, w0, mode=bmode,
                    d_low=max(0.05, a - 0.05), d_high=1.03,
                    n_iter=8, tol_r=1e-6,
                )
                w_start = ev_b["w"]
            else:
                w_start = w0
            ev = polish_slsqp(a, w_start, mode=mode, margin=1e-11, maxiter=120, ftol=1e-11)
            if ev["max_r"] > 1.0 + FEAS_TOL:
                if ev["max_r"] < 1.01:
                    ev2 = _strict_repolish(a, ev["w"], mode)
                    if ev2 is None:
                        return
                    ev = ev2
                else:
                    return
            ev["family"] = family
            ev["mode"] = mode
            _insert_top(pool, ev)
        except Exception:
            return

    # 1. Deterministic seeds across symmetric, circle, mixed, free, and multiplicity modes
    for kind in det_seeds:
        w0 = make_seed_critical_points(kind, a, rng)
        try_candidate(w0, "sym_4p", kind, use_bisection=True)
        try_candidate(w0, "circ_sym_4p", kind, use_bisection=True)
        try_candidate(w0, "free", kind, use_bisection=False)
        try_candidate(w0, "circ_free", kind, use_bisection=False)
        for mm in ("sym_2r_3p", "sym_4r_2p", "sym_6r_1p", "sym_8r"):
            try_candidate(w0, mm, kind, use_bisection=False)

    # 2. Multiplicity critical-point families (k=2..8)
    for k in range(2, 9):
        mode = f"multi_{k}_free"
        for trial in range(6):
            sk = rand_sym_seeds[trial % len(rand_sym_seeds)]
            w0 = make_seed_critical_points(sk, a, rng)
            if trial == 0:
                w0 = np.zeros(N_CRIT, dtype=np.complex128)
            elif trial == 1:
                # Place cluster near -0.2 .. -0.8
                c = -rng.uniform(0.05, 0.5)
                w0[:k] = c
            try_candidate(w0, mode, f"multi_{k}", use_bisection=False)

    # 3. Randomized conjugate-symmetric & circle-symmetric starts
    for i in range(n_sym):
        sk = rand_sym_seeds[i % len(rand_sym_seeds)]
        w0 = make_seed_critical_points(sk, a, rng)
        use_bis = (i < 16)
        mode = "polar_sym_4p" if (i % 4 == 0) else ("circ_sym_4p" if (i % 4 == 1) else "sym_4p")
        try_candidate(w0, mode, sk, use_bisection=use_bis)
        if i % 5 == 0:
            mm = ["sym_2r_3p", "sym_4r_2p", "sym_6r_1p", "sym_8r"][(i // 5) % 4]
            try_candidate(w0, mm, sk, use_bisection=False)

    # 4. Randomized fully asymmetric (16-DOF) starts
    for i in range(n_free):
        sk = rand_free_seeds[i % len(rand_free_seeds)]
        w0 = make_seed_critical_points(sk, a, rng)
        use_bis = (i < 12)
        mode = "polar_free" if (i % 3 == 0) else ("circ_free" if (i % 3 == 1) else "free")
        try_candidate(w0, mode, sk, use_bisection=use_bis)

    # 5. Near-boundary scaled seeds when a > 0.9: test scaling critical points by (1 - a)^gamma
    if a > 0.9:
        eps = 1.0 - a
        for gamma in (0.5, 0.75, 0.85, 1.0, 1.25):
            r = min(0.95, 0.5 * (eps ** (gamma - 0.0)))
            for trial in range(4):
                angs = rng.uniform(0.5 * np.pi, np.pi, 4)
                wp = r * np.exp(1j * angs)
                w0 = np.concatenate([wp, np.conj(wp)])
                try_candidate(w0, "sym_4p", f"scale_g{gamma}", use_bisection=False)
                try_candidate(w0, "circ_sym_4p", f"scale_g{gamma}", use_bisection=False)
                # Shift center slightly left of 0
                w1 = w0 - rng.uniform(0.0, min(0.3, 2.0 * eps))
                try_candidate(w1, "free", f"scale_shift_g{gamma}", use_bisection=False)

    # 6. Polish every pool member with full free 16-DOF and circ_free to make sure we didn't trap in subspace
    extra: list[dict] = []
    for cand in list(pool):
        # Direct free polish
        ev_f = polish_slsqp(a, cand["w"], mode="free", margin=1e-11, maxiter=250, ftol=1e-13)
        if ev_f["max_r"] <= 1.0 + FEAS_TOL:
            ev_f["family"] = cand["family"] + "+free"
            ev_f["mode"] = "free"
            extra.append(ev_f)
        # Symmetry-broken perturbation into free 16-DOF
        for amp in (1e-3, 1e-2):
            w_p = cand["w"] + amp * (rng.normal(size=N_CRIT) + 1j * rng.normal(size=N_CRIT))
            ev_p = polish_slsqp(a, w_p, mode="free", margin=1e-11, maxiter=220, ftol=1e-13)
            if ev_p["max_r"] <= 1.0 + FEAS_TOL:
                ev_p["family"] = cand["family"] + f"+kick{amp}"
                ev_p["mode"] = "free"
                extra.append(ev_p)
    for ev in extra:
        _insert_top(pool, ev)

    dt = time.perf_counter() - t0
    entries = []
    for c in pool:
        entries.append({
            "a": float(c["a"]),
            "d": float(c["d"]),
            "one_minus_d": float(1.0 - c["d"]),
            "ratio_1md_1ma": float((1.0 - c["d"]) / (1.0 - a)) if a < 1.0 else None,
            "max_r": float(c["max_r"]),
            "max_w": float(c["max_w"]),
            "res_a": float(c["res_a"]),
            "family": c.get("family", ""),
            "mode": c.get("mode", ""),
            "w_re": [float(x) for x in c["w"].real],
            "w_im": [float(x) for x in c["w"].imag],
            "d_all": [float(x) for x in np.sort(c["d_all"])],
            "r_roots": [float(x) for x in np.sort(c["r_roots"])],
        })
    return {"a": float(a), "elapsed_s": dt, "n_pool": len(entries), "pool": entries}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--n-sym", type=int, default=48)
    parser.add_argument("--n-free", type=int, default=48)
    parser.add_argument("--seed", type=int, default=20261219)
    parser.add_argument("--out", type=str, default="results/stage1_broad.json")
    parser.add_argument("--log", type=str, default="logs/stage1_broad.log")
    args = parser.parse_args()

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.log).parent.mkdir(parents=True, exist_ok=True)

    t_start = time.perf_counter()
    tasks = [(a, args.n_sym, args.n_free, args.seed + 1000 * i) for i, a in enumerate(A_GRID)]

    results = {}
    with open(args.log, "w") as lf:
        hdr = (
            f"Stage 1 broad search | workers={args.workers} | n_sym={args.n_sym} | "
            f"n_free={args.n_free} | seed={args.seed} | n_a={len(A_GRID)}\n"
        )
        print(hdr, end="", flush=True)
        lf.write(hdr); lf.flush()

        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = {ex.submit(_run_one_a, t): t[0] for t in tasks}
            for fut in as_completed(futs):
                res = fut.result()
                a = res["a"]
                results[f"{a:.12g}"] = res
                top = res["pool"][0]
                rat = f"{top['ratio_1md_1ma']:.5f}" if top["ratio_1md_1ma"] is not None else "  nan  "
                line = (
                    f"a={a:9.6f} | best d={top['d']:.10f} | 1-d={top['one_minus_d']:.4e} | "
                    f"(1-d)/(1-a)={rat} | max_r={top['max_r']:.12f} | "
                    f"pool={res['n_pool']} | {top['mode']:12s} | {top['family']:24s} | {res['elapsed_s']:.1f}s\n"
                )
                print(line, end="", flush=True)
                lf.write(line); lf.flush()

        total_s = time.perf_counter() - t_start
        done_msg = f"Stage 1 complete in {total_s:.1f}s\n"
        print(done_msg, end="", flush=True)
        lf.write(done_msg)

    ordered = [results[f"{a:.12g}"] for a in A_GRID]
    payload = {
        "meta": {
            "stage": 1,
            "workers": args.workers,
            "n_sym": args.n_sym,
            "n_free": args.n_free,
            "seed": args.seed,
            "total_seconds": total_s,
            "feas_tol": FEAS_TOL,
        },
        "results": ordered,
    }
    with open(args.out, "w") as f:
        json.dump(payload, f, indent=2)
    print(f"Saved {args.out}")


if __name__ == "__main__":
    main()
