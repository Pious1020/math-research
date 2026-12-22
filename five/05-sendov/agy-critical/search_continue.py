"""Stage 2: Bidirectional continuation sweeps & basin-hopping escape kicks.

Loads Stage 1 pools, runs:
- Pass 1 (forward): 0.60 -> 0.999999 propagating top-K branches + scaled ansatze
- Pass 2 (backward): 0.999999 -> 0.60 propagating top-K branches + scaled ansatze
- Pass 3 (extra pass, forward then backward on [0.85 .. 0.999999] + dense near 1)
- Heavy local basin-hopping & symmetry-breaking kicks around top candidates at every a
- Automatic detection of near-coincident critical points -> multi_k polish
- Final strict SLSQP polish (free, sym_4p, circ_free, circ_sym_4p)

Uses at most 2 CPUs (--workers 2).
"""

from __future__ import annotations

import argparse
import json
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from core import N_CRIT, eval_candidate
from optimizers import bisection_max_d, polish_slsqp

FEAS_TOL = 1e-9


def _cand_from_entry(e: dict) -> dict:
    w = np.array(e["w_re"], dtype=np.float64) + 1j * np.array(e["w_im"], dtype=np.float64)
    ev = eval_candidate(w, float(e["a"]))
    ev["family"] = e.get("family", "loaded")
    ev["mode"] = e.get("mode", "loaded")
    return ev


def _to_entry(c: dict) -> dict:
    a = float(c["a"])
    return {
        "a": a,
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
    }


def _insert_top(pool: list[dict], cand: dict, max_keep: int = 10, tol: float = 1e-4) -> bool:
    if cand["max_r"] > 1.0 + FEAS_TOL:
        return False
    if not np.isfinite(cand["d"]) or not np.isfinite(cand["max_r"]):
        return False
    if cand["max_w"] > 1.0 + 1e-6:
        return False
    p = cand["p"]
    pc = np.conj(p)
    for i, e in enumerate(pool):
        pe = e["p"]
        if np.max(np.abs(p - pe)) < tol or np.max(np.abs(pc - pe)) < tol:
            if cand["d"] > e["d"] + 1e-13:
                pool[i] = cand
                pool.sort(key=lambda x: -x["d"])
                return True
            return False
    improved = (len(pool) == 0) or (cand["d"] > pool[0]["d"] + 1e-11)
    pool.append(cand)
    pool.sort(key=lambda x: -x["d"])
    if len(pool) > max_keep:
        del pool[max_keep:]
    return improved


def _try_polish(pool: list[dict], a: float, w0: np.ndarray, modes: tuple[str, ...], family: str, maxiter: int = 240) -> None:
    for mode in modes:
        try:
            ev = polish_slsqp(a, w0, mode=mode, margin=1e-11, maxiter=maxiter, ftol=1e-13)
            if ev["max_r"] <= 1.0 + FEAS_TOL:
                ev["family"] = family
                ev["mode"] = mode
                _insert_top(pool, ev)
        except Exception:
            pass


def _transfer_seeds(w_src: np.ndarray, a_src: float, a_dst: float) -> list[tuple[np.ndarray, str]]:
    seeds = [(w_src.copy(), "direct")]
    if a_src < 1.0 - 1e-12 and a_dst < 1.0 - 1e-12:
        ratio = (1.0 - a_dst) / (1.0 - a_src)
        if 0.01 <= ratio <= 100.0:
            for g in (0.5, 0.85, 1.0):
                sc = ratio ** g
                if 0.05 <= sc <= 20.0:
                    seeds.append((w_src * sc, f"sc_o_{g}"))
                    seeds.append((a_dst + (w_src - a_src) * sc, f"sc_a_{g}"))
    return seeds


def _refine_a_with_transfer(a: float, existing_entries: list[dict], neighbor_entries: list[dict], n_kicks: int, seed: int) -> dict:
    rng = np.random.default_rng(seed)
    pool: list[dict] = []
    for e in existing_entries:
        _insert_top(pool, _cand_from_entry(e))

    old_best = pool[0]["d"] if pool else 0.0

    # Transfer from neighbors
    for ne in neighbor_entries:
        w_src = np.array(ne["w_re"], dtype=np.float64) + 1j * np.array(ne["w_im"], dtype=np.float64)
        a_src = float(ne["a"])
        for w_t, tag in _transfer_seeds(w_src, a_src, a):
            # Ensure rough magnitude inside disk
            if np.max(np.abs(w_t)) > 1.2:
                continue
            _try_polish(pool, a, w_t, ("sym_4p", "free", "circ_sym_4p", "circ_free"), f"cont_{tag}")

    # Heavy basin-hopping kicks around top 3 pool entries
    top_bases = list(pool[:3])
    for b_idx, base in enumerate(top_bases):
        wb = base["w"]
        # Direct multi-mode polish including polar and mixed symmetry
        _try_polish(pool, a, wb, ("free", "polar_free", "sym_4p", "polar_sym_4p", "circ_free", "circ_sym_4p", "sym_2r_3p", "sym_4r_2p"), f"repolish_b{b_idx}", maxiter=320)

        # Auto-detect near-coincident critical points -> multi_k polish
        dists = np.abs(wb[:, None] - wb[None, :])
        np.fill_diagonal(dists, np.inf)
        if np.min(dists) < 0.05:
            # Find largest tight cluster
            close_counts = np.sum(dists < 0.05, axis=1) + 1
            kmax = int(np.max(close_counts))
            if 2 <= kmax <= 8:
                _try_polish(pool, a, wb, (f"multi_{kmax}_free",), f"auto_multi{kmax}_b{b_idx}", maxiter=280)

        # Basin-hopping kicks
        for k in range(n_kicks):
            amp = [1e-4, 1e-3, 5e-3, 1.5e-2, 4e-2, 1e-1][k % 6]
            kind = k % 5
            if kind == 0:
                # Complex asymmetric kick (symmetry breaking)
                w_k = wb + amp * (rng.normal(size=N_CRIT) + 1j * rng.normal(size=N_CRIT))
                modes = ("free",)
            elif kind == 1:
                # Conjugate-symmetric kick (keep top 4 in upper half)
                idx = np.argsort(-wb.imag)[:4]
                wp = wb[idx].copy()
                wp.imag = np.abs(wp.imag)
                wp += amp * (rng.normal(size=4) + 1j * rng.normal(size=4))
                wp.imag = np.abs(wp.imag)
                w_k = np.concatenate([wp, np.conj(wp)])
                modes = ("sym_4p", "free")
            elif kind == 2:
                # Angular rotation kick around a
                diff = wb - a
                ang = rng.normal(0.0, amp * 2.0, N_CRIT)
                w_k = a + diff * np.exp(1j * ang)
                modes = ("free", "circ_free")
            elif kind == 3:
                # Radial kick relative to a (test moving some w_i off circle |w-a|=d)
                diff = wb - a
                rad_scale = np.clip(1.0 + rng.normal(0.0, amp * 1.5, N_CRIT), 0.7, 1.3)
                w_k = a + diff * rad_scale
                modes = ("free", "polar_free")
            else:
                # Single critical-point jump / swap kick
                w_k = wb.copy()
                i = int(rng.integers(0, N_CRIT))
                if rng.random() < 0.5:
                    w_k[i] = w_k[i] + amp * 3.0 * (rng.normal() + 1j * rng.normal())
                else:
                    # Push one critical point toward origin
                    w_k[i] = w_k[i] * rng.uniform(0.0, 0.8)
                modes = ("free",)

            _try_polish(pool, a, w_k, modes, f"kick{kind}_a{amp:.0e}_b{b_idx}", maxiter=220)

    # Extra bisection check on top candidate to verify no smoothing barrier
    if pool:
        try:
            wb = pool[0]["w"]
            ev_b = bisection_max_d(
                a, wb, mode="polar_free",
                d_low=max(0.05, pool[0]["d"] - 0.005),
                d_high=min(1.05, pool[0]["d"] + 0.03),
                n_iter=12, tol_r=1e-7,
            )
            if ev_b["max_r"] <= 1.0 + FEAS_TOL:
                ev_b["family"] = "bis_verify"
                ev_b["mode"] = "polar_free"
                _insert_top(pool, ev_b)
            ev_p = polish_slsqp(a, ev_b["w"], mode="free", margin=1e-11, maxiter=300, ftol=1e-13)
            if ev_p["max_r"] <= 1.0 + FEAS_TOL:
                ev_p["family"] = "bis_verify+free"
                ev_p["mode"] = "free"
                _insert_top(pool, ev_p)
        except Exception:
            pass

    new_best = pool[0]["d"] if pool else 0.0
    return {
        "a": float(a),
        "old_d": float(old_best),
        "new_d": float(new_best),
        "gain": float(new_best - old_best),
        "pool": [_to_entry(c) for c in pool],
    }


def _sweep_pass(
    by_a: dict[float, list[dict]],
    a_order: list[float],
    n_kicks: int,
    seed: int,
    label: str,
    lf,
) -> int:
    n_improved = 0
    for idx, a in enumerate(a_order):
        neighbors: list[dict] = []
        if idx > 0:
            neighbors.extend(by_a[a_order[idx - 1]][:5])
        if idx + 1 < len(a_order):
            neighbors.extend(by_a[a_order[idx + 1]][:3])
        res = _refine_a_with_transfer(a, by_a[a], neighbors, n_kicks=n_kicks, seed=seed + idx * 131)
        by_a[a] = res["pool"]
        if res["gain"] > 1e-8:
            n_improved += 1
        top = by_a[a][0]
        rat = f"{top['ratio_1md_1ma']:.6f}" if top["ratio_1md_1ma"] is not None else "   nan  "
        mark = " ***" if res["gain"] > 1e-7 else ""
        line = (
            f"[{label}] a={a:9.6f} | d={top['d']:.11f} | gain={res['gain']:+.2e} | "
            f"(1-d)/(1-a)={rat} | max_r={top['max_r']:.12f} | {top['mode']:12s} | {top['family']}{mark}\n"
        )
        print(line, end="", flush=True)
        lf.write(line); lf.flush()
    return n_improved


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--inp", type=str, default="results/stage1_broad.json")
    parser.add_argument("--out", type=str, default="results/stage2_best.json")
    parser.add_argument("--log", type=str, default="logs/stage2_continue.log")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--n-kicks", type=int, default=24)
    parser.add_argument("--seed", type=int, default=20261220)
    args = parser.parse_args()

    with open(args.inp) as f:
        data = json.load(f)

    by_a: dict[float, list[dict]] = {}
    for row in data["results"]:
        by_a[float(row["a"])] = row["pool"]

    a_all = sorted(by_a.keys())
    a_focus = [a for a in a_all if a >= 0.59]
    a_high = [a for a in a_all if a >= 0.85]

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.log).parent.mkdir(parents=True, exist_ok=True)

    t0 = time.perf_counter()
    with open(args.log, "w") as lf:
        hdr = f"Stage 2 continuation & basin-hopping | workers={args.workers} | n_kicks={args.n_kicks}\n"
        print(hdr, end="", flush=True); lf.write(hdr)

        # Sequential continuation passes (fast, preserves exact causal propagation!)
        _sweep_pass(by_a, a_focus, n_kicks=3, seed=args.seed, label="FWD1", lf=lf)
        _sweep_pass(by_a, list(reversed(a_focus)), n_kicks=3, seed=args.seed + 10000, label="BWD1", lf=lf)

        # Parallel heavy basin-hopping at every a in a_all (2 CPUs)
        msg = f"\n--- Parallel heavy basin-hopping ({args.n_kicks} kicks x top 3) ---\n"
        print(msg, end="", flush=True); lf.write(msg); lf.flush()

        tasks = []
        for idx, a in enumerate(a_all):
            nbrs = []
            if idx > 0:
                nbrs.extend(by_a[a_all[idx - 1]][:4])
            if idx + 1 < len(a_all):
                nbrs.extend(by_a[a_all[idx + 1]][:4])
            tasks.append((a, by_a[a], nbrs, args.n_kicks, args.seed + 50000 + idx * 97))

        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = {ex.submit(_refine_a_with_transfer, *t): t[0] for t in tasks}
            for fut in as_completed(futs):
                res = fut.result()
                a = res["a"]
                by_a[a] = res["pool"]
                top = by_a[a][0]
                rat = f"{top['ratio_1md_1ma']:.6f}" if top["ratio_1md_1ma"] is not None else "   nan  "
                mark = " ***" if res["gain"] > 1e-7 else ""
                line = (
                    f"[HOP] a={a:9.6f} | d={top['d']:.11f} | gain={res['gain']:+.2e} | "
                    f"(1-d)/(1-a)={rat} | max_r={top['max_r']:.12f} | {top['mode']:12s} | {top['family']}{mark}\n"
                )
                print(line, end="", flush=True); lf.write(line); lf.flush()

        # One final forward/backward sweep in case HOP discovered a new branch!
        _sweep_pass(by_a, a_focus, n_kicks=2, seed=args.seed + 90000, label="FWD2", lf=lf)
        _sweep_pass(by_a, list(reversed(a_focus)), n_kicks=2, seed=args.seed + 110000, label="BWD2", lf=lf)

        total_s = time.perf_counter() - t0
        done = f"\nStage 2 complete in {total_s:.1f}s\n"
        print(done, end="", flush=True); lf.write(done)

    ordered = []
    for a in a_all:
        ordered.append({"a": float(a), "n_pool": len(by_a[a]), "pool": by_a[a]})
    payload = {
        "meta": {
            "stage": 2,
            "input": args.inp,
            "workers": args.workers,
            "n_kicks": args.n_kicks,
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
