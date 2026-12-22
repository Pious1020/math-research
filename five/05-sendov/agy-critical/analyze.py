"""Stage 4: Analysis & diagnostic visualization of Sendov n=9 critical-point search.

Reads results/stage2_best.json and results/certified.json.
Produces:
- results/summary.csv (full table across all a)
- results/scaling_analysis.json (asymptotics near a -> 1^-, symmetry checks, active sets)
- results/sendov_n9_curve.png (d(a), (1-d)/(1-a), log-log scaling as a -> 1^-)
- results/sendov_n9_geometry.png (roots & critical points at representative a values)
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from core import eval_candidate


def _check_conjugate_symmetry(w: np.ndarray, tol: float = 1e-6) -> dict:
    """Measure distance of w to the nearest conjugate-symmetric set (after checking if real poly)."""
    wc = np.conj(w)
    # Match w with conj(w)
    dists = np.abs(w[:, None] - wc[None, :])
    from scipy.optimize import linear_sum_assignment
    r, c = linear_sum_assignment(dists)
    sym_err = float(np.max(dists[r, c]))
    n_real = int(np.sum(np.abs(w.imag) < 1e-5))
    n_pairs = (len(w) - n_real) // 2 if (len(w) - n_real) % 2 == 0 and sym_err < tol else None
    return {"conj_sym_err": sym_err, "is_conj_sym": sym_err < tol, "n_real_crit": n_real, "n_pairs": n_pairs}


def _check_multiplicity(w: np.ndarray, tol: float = 1e-4) -> list[int]:
    n = len(w)
    used = [False] * n
    sizes = []
    for i in range(n):
        if used[i]:
            continue
        cl = [i]
        used[i] = True
        changed = True
        while changed:
            changed = False
            for j in range(n):
                if not used[j] and any(abs(w[j] - w[m]) < tol for m in cl):
                    cl.append(j)
                    used[j] = True
                    changed = True
        sizes.append(len(cl))
    return sorted(sizes, reverse=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage2", type=str, default="results/stage2_best.json")
    parser.add_argument("--cert", type=str, default="results/certified.json")
    parser.add_argument("--out-dir", type=str, default="results")
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    with open(args.stage2) as f:
        s2 = json.load(f)
    cert_map = {}
    if Path(args.cert).exists():
        with open(args.cert) as f:
            cdata = json.load(f)
        for row in cdata["results"]:
            cert_map[round(float(row["a"]), 10)] = row

    rows = []
    for entry in s2["results"]:
        a = float(entry["a"])
        top = entry["pool"][0]
        w = np.array(top["w_re"]) + 1j * np.array(top["w_im"])
        ev = eval_candidate(w, a)
        d = ev["d"]
        d_all = np.sort(ev["d_all"])
        r_all = np.sort(ev["r_roots"])
        n_active_crit = int(np.sum(np.abs(d_all - d) < 1e-6))
        n_active_roots = int(np.sum(np.abs(r_all - 1.0) < 1e-6))
        sym = _check_conjugate_symmetry(w)
        mults = _check_multiplicity(w)

        c_row = cert_map.get(round(a, 10))
        c_ok = c_row["certified"]["certified"] if c_row else False
        c_strict = c_row["certified"]["strict_feasible_fixed_a"] if c_row else False
        c_dlo = c_row["certified"]["d_lower"] if c_row else ""
        c_rup = c_row["certified"]["r_upper"] if c_row else ""
        c_rat = c_row["certified"]["ratio_d_over_r_lower"] if c_row else ""

        rows.append({
            "a": a,
            "one_minus_a": 1.0 - a,
            "d_float": d,
            "one_minus_d": 1.0 - d,
            "ratio_1md_1ma": ((1.0 - d) / (1.0 - a)) if a < 1.0 else np.nan,
            "max_r_float": ev["max_r"],
            "max_w_float": ev["max_w"],
            "n_active_crit": n_active_crit,
            "n_active_roots": n_active_roots,
            "is_conj_sym": sym["is_conj_sym"],
            "conj_sym_err": sym["conj_sym_err"],
            "n_real_crit": sym["n_real_crit"],
            "crit_mults": str(mults),
            "mode": top.get("mode", ""),
            "family": top.get("family", ""),
            "cert_ok": c_ok,
            "cert_strict": c_strict,
            "cert_d_lower": c_dlo,
            "cert_r_upper": c_rup,
            "cert_ratio_d_over_r": c_rat,
            "d_gap_2nd": float(d_all[1] - d_all[0]) if len(d_all) > 1 else 0.0,
            "d_max_crit": float(d_all[-1]),
            "n_pool": len(entry["pool"]),
            "runner_up_gap": float(top["d"] - entry["pool"][1]["d"]) if len(entry["pool"]) > 1 else np.nan,
        })

    # Write CSV
    csv_path = out_dir / "summary.csv"
    with open(csv_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    # Scaling fit near a -> 1^- (for a in [0.95, 0.999999])
    near1 = [r for r in rows if 0.94 <= r["a"] < 1.0]
    eps = np.array([1.0 - r["a"] for r in near1])
    omd = np.array([r["one_minus_d"] for r in near1])
    valid = (eps > 0) & (omd > 0)
    if np.sum(valid) >= 3:
        log_e = np.log(eps[valid])
        log_d = np.log(omd[valid])
        slope, intercept = np.polyfit(log_e, log_d, 1)
        pref = float(np.exp(intercept))
    else:
        slope, pref = float("nan"), float("nan")

    # Fit very close to 1 (a >= 0.99)
    vnear = [r for r in rows if 0.989 <= r["a"] < 1.0]
    veps = np.array([1.0 - r["a"] for r in vnear])
    vomd = np.array([r["one_minus_d"] for r in vnear])
    vvalid = (veps > 0) & (vomd > 0)
    if np.sum(vvalid) >= 3:
        vslope, vintercept = np.polyfit(np.log(veps[vvalid]), np.log(vomd[vvalid]), 1)
        vpref = float(np.exp(vintercept))
    else:
        vslope, vpref = float("nan"), float("nan")

    # Summary stats
    max_d_row = max(rows, key=lambda r: r["d_float"])
    asym_wins = [r for r in rows if not r["is_conj_sym"]]
    strict_all = all(r["cert_strict"] for r in rows if r["a"] >= 0.6)

    analysis = {
        "n_a_total": len(rows),
        "max_d_observed": max_d_row["d_float"],
        "max_d_at_a": max_d_row["a"],
        "all_ge_06_strictly_certified": strict_all,
        "any_asymmetric_best": len(asym_wins) > 0,
        "asymmetric_a_values": [r["a"] for r in asym_wins],
        "scaling_fit_a_ge_0.94": {"model": "1-d ~ C * (1-a)^alpha", "alpha": float(slope), "C": pref},
        "scaling_fit_a_ge_0.99": {"model": "1-d ~ C * (1-a)^alpha", "alpha": float(vslope), "C": vpref},
        "near1_table": [
            {
                "a": r["a"],
                "1-a": r["one_minus_a"],
                "d": r["d_float"],
                "1-d": r["one_minus_d"],
                "(1-d)/(1-a)": r["ratio_1md_1ma"],
                "n_active_crit": r["n_active_crit"],
                "n_active_roots": r["n_active_roots"],
                "is_conj_sym": r["is_conj_sym"],
                "crit_mults": r["crit_mults"],
            }
            for r in rows if r["a"] >= 0.6
        ],
    }
    with open(out_dir / "scaling_analysis.json", "w") as f:
        json.dump(analysis, f, indent=2)

    # Plot 1: curve and scaling
    a_arr = np.array([r["a"] for r in rows])
    d_arr = np.array([r["d_float"] for r in rows])
    mask = a_arr >= 0.6
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))

    axes[0].plot(a_arr[mask], d_arr[mask], "o-", markersize=4, label="max min|a-w_i| (n=9)")
    axes[0].plot(a_arr[mask], 0.5 * (1.0 + a_arr[mask]), "--", color="gray", label="(1+a)/2 (n=2)")
    axes[0].plot(a_arr[mask], a_arr[mask], ":", color="lightcoral", label="a (z^9 - a^9)")
    axes[0].axhline(1.0, color="black", linewidth=0.8)
    axes[0].set_xlabel("a")
    axes[0].set_ylabel("d(a)")
    axes[0].set_title("Sendov n=9: d(a) vs a")
    axes[0].legend(fontsize=8)
    axes[0].grid(True, alpha=0.3)

    rat_arr = np.array([r["ratio_1md_1ma"] for r in rows])
    axes[1].plot(a_arr[mask], rat_arr[mask], "s-", markersize=4, color="tab:green")
    axes[1].axhline(0.5, color="gray", linestyle="--", label="0.5 (n=2)")
    axes[1].set_xlabel("a")
    axes[1].set_ylabel("(1 - d(a)) / (1 - a)")
    axes[1].set_title("Boundary Slope Ratio")
    axes[1].legend(fontsize=8)
    axes[1].grid(True, alpha=0.3)

    m_log = (a_arr >= 0.8) & (a_arr < 1.0)
    axes[2].loglog(1.0 - a_arr[m_log], 1.0 - d_arr[m_log], "o-", markersize=4, color="tab:orange", label="data")
    if np.isfinite(vslope):
        ex = np.logspace(np.log10(np.min(1.0 - a_arr[m_log])), np.log10(np.max(1.0 - a_arr[m_log])), 50)
        axes[2].loglog(ex, vpref * ex ** vslope, "--", color="black", label=f"fit: {vpref:.3f} (1-a)^{vslope:.4f}")
    axes[2].set_xlabel("1 - a")
    axes[2].set_ylabel("1 - d(a)")
    axes[2].set_title("Log-Log Scaling as a -> 1-")
    axes[2].legend(fontsize=8)
    axes[2].grid(True, which="both", alpha=0.3)

    fig.tight_layout()
    fig.savefig(out_dir / "sendov_n9_curve.png", dpi=150)
    plt.close(fig)

    # Plot 2: geometry at representative a values
    reps = [0.60, 0.75, 0.86, 0.90, 0.95, 0.99]
    by_a = {round(float(e["a"]), 6): e["pool"][0] for e in s2["results"]}
    fig, axes = plt.subplots(2, 3, figsize=(13, 8.5))
    th = np.linspace(0, 2 * np.pi, 400)
    for ax, ar in zip(axes.ravel(), reps):
        top = by_a.get(round(ar, 6))
        if top is None:
            ax.set_visible(False)
            continue
        w = np.array(top["w_re"]) + 1j * np.array(top["w_im"])
        ev = eval_candidate(w, ar)
        d = ev["d"]
        ax.plot(np.cos(th), np.sin(th), "k-", linewidth=0.8, alpha=0.6)
        ax.plot(ar + d * np.cos(th), d * np.sin(th), "--", color="tab:red", linewidth=0.9, alpha=0.7)
        ax.scatter(ev["z"].real, ev["z"].imag, s=42, facecolors="none", edgecolors="tab:blue", linewidths=1.5, label="roots")
        ax.scatter(w.real, w.imag, s=36, marker="x", color="tab:red", linewidths=1.5, label="crit pts")
        ax.scatter([ar], [0.0], s=60, marker="*", color="gold", edgecolor="black", zorder=5, label="a")
        ax.set_aspect("equal")
        ax.set_xlim(-1.15, 1.15)
        ax.set_ylim(-1.15, 1.15)
        ax.set_title(f"a={ar:.2f}, d={d:.6f}\n(1-d)/(1-a)={(1-d)/(1-ar):.4f}")
        ax.grid(True, alpha=0.2)
    axes[0, 0].legend(fontsize=7, loc="lower left")
    fig.tight_layout()
    fig.savefig(out_dir / "sendov_n9_geometry.png", dpi=150)
    plt.close(fig)

    print(f"Wrote {csv_path}, scaling_analysis.json, and 2 plots in {out_dir}")
    print(f"Scaling fit (a >= 0.94): 1-d ~ {pref:.5f} * (1-a)^{slope:.6f}")
    print(f"Scaling fit (a >= 0.99): 1-d ~ {vpref:.5f} * (1-a)^{vslope:.6f}")
    print(f"Max d observed: {max_d_row['d_float']:.12f} at a={max_d_row['a']}")
    print(f"Any asymmetric best: {len(asym_wins)} -> {[r['a'] for r in asym_wins]}")


if __name__ == "__main__":
    main()
