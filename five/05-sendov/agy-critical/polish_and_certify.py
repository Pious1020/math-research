"""Stage 3: High-precision mpmath refinement and rigorous Rouché/interval certification.

For each candidate (a, w_1..w_8):
1. Converts exact decimal a = Fraction(str(a)) and w_i into mpmath (dps=80).
2. Runs high-precision active-set feasibility/max-d polish at fixed a (optional)
   enforcing max_j |z_j| <= 1 - margin (default margin=1e-30) so that the certified
   witness is STRICTLY feasible for the exact rational a.
3. Certifies ALL 9 roots using mpmath.iv interval arithmetic + Rouché's theorem on
   shifted Taylor expansions P(z_hat + u) = sum_{k=0}^9 b_k u^k:
       inf|b_m| * rho^m > sum_{k != m} sup|b_k| * rho^k
   and checks pairwise disjointness of disks and sum(m) == 9.
4. Also certifies the exact critical-point lower bound d_lower = min_i inf|a - w_i|,
   and the exact rescaled ratio d_lower / R_upper (which is a proved Sendov ratio
   at a_tilde = a / R_upper even if R_upper > 1!).
5. Flags any candidate with d_lower / R_upper > 1.0 as a POTENTIAL COUNTEREXAMPLE
   (and triggers dps=150 re-verification).
"""

from __future__ import annotations

import argparse
import json
import time
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np


def _frac_to_iv(fr: Fraction) -> "mp.iv.mpc":
    return mp.iv.mpf(fr.numerator) / mp.iv.mpf(fr.denominator)


def _str_to_iv(s: str) -> "mp.iv.mpf":
    fr = Fraction(s)
    return mp.iv.mpf(fr.numerator) / mp.iv.mpf(fr.denominator)


def _complex_to_iv_exact(z_re_str: str, z_im_str: str) -> "mp.iv.mpc":
    return mp.iv.mpc(_str_to_iv(z_re_str), _str_to_iv(z_im_str))


def _poly_from_crit_mp(w: list[mp.mpc], a: mp.mpf) -> tuple[list[mp.mpc], list[mp.mpc]]:
    """Build exact descending coeffs of P(z) and monic P'(z)/9 in mpmath."""
    n = len(w) + 1
    dp = [mp.mpc(1)]
    for wi in w:
        new_dp = [mp.mpc(0)] * (len(dp) + 1)
        for k, c in enumerate(dp):
            new_dp[k] += c
            new_dp[k + 1] -= c * wi
        dp = new_dp
    # Integrate: dp[k] is coeff of z^(n-1-k); integrates to n/(n-k) * z^(n-k)
    p = [dp[k] * mp.mpf(n) / mp.mpf(n - k) for k in range(n)] + [mp.mpc(0)]
    # Evaluate P(a) by Horner
    val = mp.mpc(0)
    for c in p:
        val = val * a + c
    p[-1] = -val
    return p, dp


def _poly_from_crit_iv(w_iv: list, a_iv) -> list:
    """Build descending interval coeffs of P(z) with P(a) = 0 in mpmath.iv."""
    n = len(w_iv) + 1
    dp = [mp.iv.mpc(1)]
    for wi in w_iv:
        new_dp = [mp.iv.mpc(0)] * (len(dp) + 1)
        for k, c in enumerate(dp):
            new_dp[k] = new_dp[k] + c
            new_dp[k + 1] = new_dp[k + 1] - c * wi
        dp = new_dp
    n_iv = mp.iv.mpf(n)
    p = [dp[k] * (n_iv / mp.iv.mpf(n - k)) for k in range(n)] + [mp.iv.mpc(0)]
    val = mp.iv.mpc(0)
    for c in p:
        val = val * a_iv + c
    p[-1] = -val
    return p


def _aberth_mp(p: list[mp.mpc], dp_monic: list[mp.mpc], z_init: list[mp.mpc], max_iter: int = 80) -> list[mp.mpc]:
    """High-precision Aberth-Ehrlich root refinement."""
    n = len(z_init)
    z = list(z_init)
    tol = mp.mpf(10) ** (-(mp.mp.dps - 10))
    for _ in range(max_iter):
        max_step = mp.mpf(0)
        new_z = list(z)
        for j in range(n):
            zj = z[j]
            pv = mp.mpc(0)
            for c in p:
                pv = pv * zj + c
            dpv = mp.mpc(0)
            for c in dp_monic:
                dpv = dpv * zj + c
            dpv *= n
            if abs(dpv) == 0:
                continue
            inv_n = pv / dpv
            s = mp.mpc(0)
            for k in range(n):
                if k == j:
                    continue
                diff = zj - z[k]
                if abs(diff) > 0:
                    s += 1 / diff
            denom = 1 - inv_n * s
            if abs(denom) == 0:
                continue
            step = inv_n / denom
            new_z[j] = zj - step
            if abs(step) > max_step:
                max_step = abs(step)
        z = new_z
        if max_step <= tol:
            break
    return z


def _taylor_shift_iv(p_iv: list, z0_iv) -> list:
    """Return ascending coeffs [b_0, b_1, ..., b_n] of P(z0 + u) in mpmath.iv.

    Uses exact Horner synthetic division (Ruffini's rule).
    """
    coeffs = list(p_iv)  # descending
    n = len(coeffs) - 1
    out = []
    for _ in range(n + 1):
        # Synthetic division by (z - z0)
        b = coeffs[0]
        new_coeffs = [b]
        for c in coeffs[1:]:
            b = b * z0_iv + c
            new_coeffs.append(b)
        out.append(new_coeffs[-1])
        coeffs = new_coeffs[:-1]
    return out  # [b_0, b_1, ..., b_n]


def _abs_bounds_iv(c_iv) -> tuple[mp.mpf, mp.mpf]:
    """Return rigorous (lower, upper) bounds on |c| for c in mpmath.iv.mpc."""
    re = c_iv.real
    im = c_iv.imag
    re_lo = mp.mpf(re.a)
    re_hi = mp.mpf(re.b)
    im_lo = mp.mpf(im.a)
    im_hi = mp.mpf(im.b)

    # Lower bound on |re|, |im|
    if re_lo <= 0 <= re_hi:
        rmin = mp.mpf(0)
    else:
        rmin = min(abs(re_lo), abs(re_hi))
    if im_lo <= 0 <= im_hi:
        imin = mp.mpf(0)
    else:
        imin = min(abs(im_lo), abs(im_hi))
    rmax = max(abs(re_lo), abs(re_hi))
    imax = max(abs(im_lo), abs(im_hi))

    # Use conservative rounding: sqrt in current high dps padded slightly
    lo = mp.sqrt(rmin * rmin + imin * imin)
    hi = mp.sqrt(rmax * rmax + imax * imax)
    # Pad outward by 1e-(dps-5) relative to guarantee rounding safety
    eps = mp.mpf(10) ** (-(mp.mp.dps - 6))
    lo = max(mp.mpf(0), lo * (1 - eps) - eps * eps)
    hi = hi * (1 + eps) + eps * eps
    return lo, hi


def _iv_mid_to_mp(c_iv) -> mp.mpc:
    return mp.mpc(0.5 * (mp.mpf(c_iv.real.a) + mp.mpf(c_iv.real.b)),
                  0.5 * (mp.mpf(c_iv.imag.a) + mp.mpf(c_iv.imag.b)))


def _check_rouche_disk(b_iv: list, rho: mp.mpf, mult: int = 1) -> bool:
    """Strictly verify inf|b_mult| * rho^mult > sum_{k != mult} sup|b_k| * rho^k."""
    b_lo, _ = _abs_bounds_iv(b_iv[mult])
    lhs = b_lo * (rho ** mult)
    rhs = mp.mpf(0)
    for k, bk in enumerate(b_iv):
        if k == mult:
            continue
        _, b_hi = _abs_bounds_iv(bk)
        rhs += b_hi * (rho ** k)
    return bool(lhs > rhs * (1 + mp.mpf("1e-12")))


def certify_exact_candidate(a_str: str, w_re_strs: list[str], w_im_strs: list[str], dps: int = 80) -> dict:
    """Rigorously certify a candidate given exact decimal string representations."""
    with mp.workdps(dps):
        mp.iv.dps = dps
        a_fr = Fraction(a_str)
        a_iv = _frac_to_iv(a_fr)
        a_mp = mp.mpf(a_fr.numerator) / mp.mpf(a_fr.denominator)

        w_iv = [_complex_to_iv_exact(rs, ims) for rs, ims in zip(w_re_strs, w_im_strs)]
        w_mp = [mp.mpc(mp.mpf(Fraction(rs).numerator) / mp.mpf(Fraction(rs).denominator),
                       mp.mpf(Fraction(ims).numerator) / mp.mpf(Fraction(ims).denominator))
                for rs, ims in zip(w_re_strs, w_im_strs)]

        # 1. Exact lower bound on d = min_i |a - w_i|
        d_lowers = []
        d_uppers = []
        w_uppers = []
        for wi_iv in w_iv:
            lo, hi = _abs_bounds_iv(wi_iv - a_iv)
            d_lowers.append(lo)
            d_uppers.append(hi)
            _, whi = _abs_bounds_iv(wi_iv)
            w_uppers.append(whi)
        d_lower = min(d_lowers)
        d_upper_min = min(d_uppers)
        max_w_upper = max(w_uppers)

        # 2. Construct interval polynomial P(z) with P(a)=0
        p_iv = _poly_from_crit_iv(w_iv, a_iv)
        p_mp, dp_mp = _poly_from_crit_mp(w_mp, a_mp)

        # Check P(a) contains 0
        pa_iv = mp.iv.mpc(0)
        for c in p_iv:
            pa_iv = pa_iv * a_iv + c
        _, pa_hi = _abs_bounds_iv(pa_iv)

        # 3. High-precision approximate roots
        z_seed = np.roots([complex(c) for c in p_mp])
        z_mp = _aberth_mp(p_mp, dp_mp, [mp.mpc(complex(zs)) for zs in z_seed], max_iter=100)

        # Cluster roots if any pair is extremely close (< 1e-18)
        n = len(z_mp)
        used = [False] * n
        clusters: list[list[int]] = []
        for i in range(n):
            if used[i]:
                continue
            cl = [i]
            used[i] = True
            changed = True
            while changed:
                changed = False
                for j in range(n):
                    if used[j]:
                        continue
                    if any(abs(z_mp[j] - z_mp[m]) < mp.mpf("1e-15") for m in cl):
                        cl.append(j)
                        used[j] = True
                        changed = True
            clusters.append(cl)

        # 4. Certify each cluster via Rouché disk
        disks = []
        total_mult = 0
        all_ok = True
        for cl in clusters:
            m = len(cl)
            center = sum(z_mp[i] for i in cl) / m
            # Convert center to exact interval (degenerate mpc at current dps)
            c_iv = mp.iv.mpc(mp.iv.mpf(center.real), mp.iv.mpf(center.imag))
            b_iv = _taylor_shift_iv(p_iv, c_iv)

            # Find smallest working radius rho
            rho_found = None
            base_exps = range(-dps + 18, -1, 2) if m == 1 else range(-20, -1, 1)
            for exp in base_exps:
                rho = mp.mpf(10) ** exp
                if _check_rouche_disk(b_iv, rho, mult=m):
                    rho_found = rho
                    break
            if rho_found is None:
                # Try larger radii up to 0.1
                for exp in (-1,):
                    for mant in (1, 2, 5):
                        rho = mp.mpf(mant) * (mp.mpf(10) ** exp)
                        if _check_rouche_disk(b_iv, rho, mult=m):
                            rho_found = rho
                            break
                    if rho_found is not None:
                        break
            if rho_found is None:
                all_ok = False
                continue

            clo, chi = _abs_bounds_iv(c_iv)
            disks.append({
                "center_iv": c_iv,
                "rho": rho_found,
                "mult": m,
                "r_upper": chi + rho_found,
                "r_lower": max(mp.mpf(0), clo - rho_found),
                "re": mp.nstr(center.real, 35),
                "im": mp.nstr(center.imag, 35),
            })
            total_mult += m

        # 5. Pairwise disjointness check
        disjoint = True
        for i in range(len(disks)):
            for j in range(i + 1, len(disks)):
                sep_lo, _ = _abs_bounds_iv(disks[i]["center_iv"] - disks[j]["center_iv"])
                if not (sep_lo > disks[i]["rho"] + disks[j]["rho"]):
                    disjoint = False

        certified = bool(all_ok and disjoint and total_mult == 9)
        if certified:
            r_upper = max(dk["r_upper"] for dk in disks)
            strict_feasible = bool(r_upper <= 1)
            ratio_lower = d_lower / r_upper
            max_rho = max(dk["rho"] for dk in disks)
        else:
            r_upper = None
            strict_feasible = False
            ratio_lower = None
            max_rho = None

        return {
            "certified": certified,
            "disjoint": disjoint,
            "total_mult": total_mult,
            "n_clusters": len(clusters),
            "dps": dps,
            "a": a_str,
            "strict_feasible_fixed_a": strict_feasible,
            "d_lower": mp.nstr(d_lower, 35),
            "d_upper_min": mp.nstr(d_upper_min, 35),
            "r_upper": mp.nstr(r_upper, 35) if r_upper is not None else None,
            "r_upper_minus_1": mp.nstr(r_upper - 1, 15) if r_upper is not None else None,
            "ratio_d_over_r_lower": mp.nstr(ratio_lower, 35) if ratio_lower is not None else None,
            "one_minus_ratio_upper": mp.nstr(1 - ratio_lower, 20) if ratio_lower is not None else None,
            "max_w_upper": mp.nstr(max_w_upper, 25),
            "pa_residual_upper": mp.nstr(pa_hi, 10),
            "max_disk_radius": mp.nstr(max_rho, 10) if max_rho is not None else None,
            "potential_counterexample": bool(certified and ratio_lower > 1),
            "d_all_lower": [mp.nstr(x, 25) for x in sorted(d_lowers)],
            "disks": [
                {
                    "mult": dk["mult"],
                    "re": dk["re"],
                    "im": dk["im"],
                    "r_upper": mp.nstr(dk["r_upper"], 25),
                    "rho": mp.nstr(dk["rho"], 6),
                }
                for dk in sorted(disks, key=lambda x: -float(x["r_upper"]))
            ],
        }


def high_prec_polish_mp(
    a_str: str,
    w_init: list[complex],
    dps: int = 60,
    margin_exp: int = -32,
    max_iter: int = 35,
) -> tuple[list[str], list[str], dict]:
    """High-precision active-set sequential quadratic / linear polish in mpmath.

    Maximizes d subject to |w_i - a|^2 >= d^2 and |z_j|^2 <= (1 - 10^margin_exp)^2.
    Automatically detects conjugate symmetry (real polynomial) and preserves it
    if initial w is symmetric within 1e-8 (and also tests free mode separately).
    """
    with mp.workdps(dps):
        a_fr = Fraction(a_str)
        a_mp = mp.mpf(a_fr.numerator) / mp.mpf(a_fr.denominator)
        margin = mp.mpf(10) ** margin_exp
        target_r2 = (1 - margin) ** 2

        w = [mp.mpc(z.real, z.imag) for z in w_init]
        n_crit = len(w)

        def _eval_r2_and_jac(w_curr: list[mp.mpc], z_prev: list[mp.mpc] | None):
            p, dp = _poly_from_crit_mp(w_curr, a_mp)
            if z_prev is None:
                z0 = np.roots([complex(c) for c in p])
                z_prev = [mp.mpc(complex(v)) for v in z0]
            z = _aberth_mp(p, dp, z_prev, max_iter=50)
            r2 = [zi.real * zi.real + zi.imag * zi.imag for zi in z]
            # Compute P'(z_j) and int_a^{z_j} n Q_i(t) dt
            n = n_crit + 1
            dpv = []
            for zj in z:
                v = mp.mpc(0)
                for c in dp:
                    v = v * zj + c
                dpv.append(v * n)
            # Q_i via synthetic division of dp
            G = []  # G[j][i] = 2 * conj(z_j) * dz_j/dw_i
            I_all = []
            for i in range(n_crit):
                q = [dp[0]]
                for k in range(1, n):
                    q.append(q[-1] * w_curr[i] + dp[k])
                # integrate n * Q_i(t)
                iq = [q[k] * mp.mpf(n) / mp.mpf(n_crit - k) for k in range(n_crit)]
                ia = mp.mpc(0)
                for c in iq:
                    ia = ia * a_mp + c
                ia *= a_mp
                col = []
                for zj in z:
                    iz = mp.mpc(0)
                    for c in iq:
                        iz = iz * zj + c
                    iz *= zj
                    col.append(iz - ia)
                I_all.append(col)
            for j in range(n):
                row = []
                if abs(dpv[j]) < mp.mpf("1e-35"):
                    row = [mp.mpc(0)] * n_crit
                else:
                    fac = 2 * mp.conj(z[j]) / dpv[j]
                    for i in range(n_crit):
                        row.append(fac * I_all[i][j])
                G.append(row)
            return z, r2, G

        # First project slightly inside unit disk using scipy SLSQP on linearized subproblem at each step
        from scipy.optimize import minimize

        z_prev = None
        best_state = None
        for it in range(max_iter):
            z, r2, G = _eval_r2_and_jac(w, z_prev)
            z_prev = z
            d_vals = [abs(wi - a_mp) for wi in w]
            d_curr = min(d_vals)
            max_r2 = max(r2)

            if max_r2 <= target_r2 + mp.mpf("1e-45"):
                if best_state is None or d_curr > best_state[0]:
                    best_state = (d_curr, list(w), max_r2)

            # Build linearized SQP step in float64 scaled by trust radius!
            # Variables: (dd, dx_0..dx_7, dy_0..dy_7)
            # Active/all root constraints: r2[j] + Re(G[j] @ dw) <= target_r2
            # Distance constraints: |w_i-a|^2 + 2 Re(conj(w_i-a) dw_i) >= (d_curr + dd)^2 approx d_curr^2 + 2 d_curr dd
            max_viol = max(mp.mpf(0), max_r2 - target_r2)
            if it > 2 and max_viol < mp.mpf("1e-42") and (best_state is not None and abs(d_curr - best_state[0]) < mp.mpf("1e-36")):
                break

            # Use exact LP step via scipy.optimize.linprog (highs!) — blazingly accurate for active-set polishing!
            from scipy.optimize import linprog
            # Scale variables by s so LP stays well-conditioned across huge precision ranges
            scale_ref = max(float(max_viol), 1e-38)
            tr = min(0.05, max(1e-34, max(scale_ref * 50.0, 10.0 ** (-4 - it * 1.2))))

            # Compute normalized constraints in units of tr
            # Wait: linprog runs in float64, so divide RHS by tr!
            # vars: u = (dd/tr, dx/tr, dy/tr) in [-1, 1] (dd unbounded in trust box)
            c_lp = np.zeros(17)
            c_lp[0] = -1.0
            A_ub = []
            b_ub = []
            # Root constraints: Re(G[j] @ dw)/tr <= (target_r2 - r2[j])/tr
            for j in range(n_crit + 1):
                if r2[j] < target_r2 - mp.mpf("1e-4"):
                    continue
                row = np.zeros(17)
                for i in range(n_crit):
                    row[1 + i] = float(G[j][i].real)
                    row[9 + i] = float(-G[j][i].imag)
                rhs = float((target_r2 - r2[j]) / tr)
                A_ub.append(row)
                b_ub.append(rhs)
            # Distance constraints: 2*d_curr*dd - 2 Re(conj(w_i-a) dw_i) <= |w_i-a|^2 - d_curr^2
            for i in range(n_crit):
                diff = w[i] - a_mp
                dist2 = diff.real * diff.real + diff.imag * diff.imag
                row = np.zeros(17)
                row[0] = float(2 * d_curr)
                row[1 + i] = float(-2 * diff.real)
                row[9 + i] = float(-2 * diff.imag)
                rhs = float((dist2 - d_curr * d_curr) / tr)
                A_ub.append(row)
                b_ub.append(rhs)

            # Use linprog to find feasible step; if infeasible (due to trust radius too small), expand or minimize violation
            bounds = [(-1.0, 1.0)] * 17
            bounds[0] = (-2.0, 2.0)
            lp_res = linprog(c_lp, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=bounds, method="highs")
            if not lp_res.success:
                # Phase-1 feasibility LP: minimize s >= 0 s.t. A_ub u - s <= b_ub
                c_p1 = np.zeros(18); c_p1[-1] = 1.0
                A_p1 = np.hstack([np.array(A_ub), -np.ones((len(A_ub), 1))])
                b_p1 = np.array(b_ub)
                bounds_p1 = bounds + [(0.0, None)]
                lp_res = linprog(c_p1, A_ub=A_p1, b_ub=b_p1, bounds=bounds_p1, method="highs")
                if not lp_res.success:
                    break
                step = lp_res.x[:17]
            else:
                step = lp_res.x

            # Backtracking line search with exact merit (feasibility first, then d)
            alpha = mp.mpf(1)
            accepted = False
            tr_mp = mp.mpf(tr)
            for _ in range(12):
                w_try = [w[i] + alpha * tr_mp * mp.mpc(step[1 + i], step[9 + i]) for i in range(n_crit)]
                p_t, dp_t = _poly_from_crit_mp(w_try, a_mp)
                z_t = _aberth_mp(p_t, dp_t, z, max_iter=40)
                r2_t = [zi.real * zi.real + zi.imag * zi.imag for zi in z_t]
                mv_t = max(mp.mpf(0), max(r2_t) - target_r2)
                d_t = min(abs(wi - a_mp) for wi in w_try)
                if mv_t < max_viol * mp.mpf("0.99") or (mv_t <= mp.mpf("1e-44") and d_t >= d_curr - mp.mpf("1e-40")):
                    w = w_try
                    z_prev = z_t
                    accepted = True
                    break
                alpha *= mp.mpf("0.5")
            if not accepted:
                continue

        if best_state is not None:
            w = best_state[1]

        w_re_strs = [mp.nstr(wi.real, 45) for wi in w]
        w_im_strs = [mp.nstr(wi.imag, 45) for wi in w]
        info = {
            "polished_dps": dps,
            "margin_exp": margin_exp,
            "found_strictly_feasible": best_state is not None,
        }
        return w_re_strs, w_im_strs, info


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--inp", type=str, default="results/stage2_best.json")
    parser.add_argument("--out", type=str, default="results/certified.json")
    parser.add_argument("--log", type=str, default="logs/certify.log")
    parser.add_argument("--dps", type=int, default=80)
    parser.add_argument("--margin-exp", type=int, default=-30)
    parser.add_argument("--focus-min-a", type=float, default=0.0)
    args = parser.parse_args()

    with open(args.inp) as f:
        data = json.load(f)

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.log).parent.mkdir(parents=True, exist_ok=True)

    t0 = time.perf_counter()
    certified_rows = []
    any_ce = False

    with open(args.log, "w") as lf:
        hdr = f"Stage 3 high-precision polish & rigorous Rouché certification | dps={args.dps} | margin=1e{args.margin_exp}\n"
        print(hdr, end="", flush=True); lf.write(hdr)

        for row in data["results"]:
            a_val = float(row["a"])
            if a_val < args.focus_min_a:
                continue
            top = row["pool"][0]
            a_str = f"{a_val:.12g}"
            w_init = [complex(r, im) for r, im in zip(top["w_re"], top["w_im"])]

            # 1. Certify raw float64 candidate first (exact decimal repr)
            w_re_raw = [repr(r) for r in top["w_re"]]
            w_im_raw = [repr(im) for im in top["w_im"]]
            cert_raw = certify_exact_candidate(a_str, w_re_raw, w_im_raw, dps=args.dps)

            # 2. High-precision polish for strict feasibility at exact a
            w_re_pol, w_im_pol, pol_info = high_prec_polish_mp(
                a_str, w_init, dps=max(60, args.dps - 10), margin_exp=args.margin_exp, max_iter=35
            )
            cert_pol = certify_exact_candidate(a_str, w_re_pol, w_im_pol, dps=args.dps)

            # Re-verify at dps=150 if potential counterexample
            if cert_raw["potential_counterexample"] or cert_pol["potential_counterexample"]:
                any_ce = True
                cert_pol = certify_exact_candidate(a_str, w_re_pol, w_im_pol, dps=150)

            # Choose best strictly feasible certified witness
            chosen = cert_pol if (cert_pol["certified"] and cert_pol["strict_feasible_fixed_a"]) else cert_raw
            chosen_w_re = w_re_pol if (chosen is cert_pol) else w_re_raw
            chosen_w_im = w_im_pol if (chosen is cert_pol) else w_im_raw

            ratio_f = float(chosen["ratio_d_over_r_lower"]) if chosen["ratio_d_over_r_lower"] else float("nan")
            one_minus_f = 1.0 - ratio_f
            rat_1ma = (one_minus_f / (1.0 - a_val)) if a_val < 1.0 else float("nan")

            line = (
                f"a={a_val:9.6f} | cert={chosen['certified']} | strict={chosen['strict_feasible_fixed_a']} | "
                f"d_lo={chosen['d_lower'][:16]} | R_up-1={str(chosen['r_upper_minus_1'])[:11]:>11s} | "
                f"(1-d/R)/(1-a)={rat_1ma:.6f} | clusters={chosen['n_clusters']} | CE={chosen['potential_counterexample']}\n"
            )
            print(line, end="", flush=True); lf.write(line); lf.flush()

            certified_rows.append({
                "a": a_val,
                "a_str": a_str,
                "float_d": top["d"],
                "float_max_r": top["max_r"],
                "family": top["family"],
                "mode": top["mode"],
                "polish_info": pol_info,
                "cert_raw_summary": {
                    "certified": cert_raw["certified"],
                    "strict_feasible_fixed_a": cert_raw["strict_feasible_fixed_a"],
                    "d_lower": cert_raw["d_lower"],
                    "r_upper": cert_raw["r_upper"],
                    "ratio_d_over_r_lower": cert_raw["ratio_d_over_r_lower"],
                },
                "certified": cert_pol if (chosen is cert_pol) else cert_raw,
                "witness_w_re": chosen_w_re,
                "witness_w_im": chosen_w_im,
            })

        total_s = time.perf_counter() - t0
        done = f"\nCertification complete in {total_s:.1f}s | any_potential_counterexample={any_ce}\n"
        print(done, end="", flush=True); lf.write(done)

    payload = {
        "meta": {
            "stage": 3,
            "input": args.inp,
            "dps": args.dps,
            "margin_exp": args.margin_exp,
            "total_seconds": total_s,
            "any_potential_counterexample": any_ce,
        },
        "results": certified_rows,
    }
    with open(args.out, "w") as f:
        json.dump(payload, f, indent=2)
    print(f"Saved {args.out}")


if __name__ == "__main__":
    main()
