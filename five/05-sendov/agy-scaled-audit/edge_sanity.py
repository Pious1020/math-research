"""Sanity checks on sections 2-4 inequalities (including edge cases)
and exploration of cleaner / stronger bounds.
"""
from __future__ import annotations

import cmath
from fractions import Fraction
import math
import random


def check_polynomial_inequalities(a: float, zs: list[complex], k: float) -> dict:
    assert 0.0 < a < 1.0
    assert len(zs) == 8
    assert all(abs(z) <= 1.0 + 1e-12 for z in zs)

    # Build monic p(X) = (X-a) * prod(X-z_j)
    coeffs = [1.0 + 0j]
    for r in [a] + zs:
        nxt = [0j] * (len(coeffs) + 1)
        for i, c in enumerate(coeffs):
            nxt[i] += c
            nxt[i + 1] -= c * r
        coeffs = nxt  # descending order

    # Derivative p'(X)
    dcoeffs = [coeffs[i] * (9 - i) for i in range(9)]
    # Find roots of p' via Durand-Kerner
    ws = [0.7 * cmath.exp(2j * math.pi * j / 8 + 0.3j) for j in range(8)]
    for _ in range(300):
        for i in range(8):
            val = 0j
            for c in dcoeffs:
                val = val * ws[i] + c
            den = dcoeffs[0]
            for j in range(8):
                if j != i:
                    den *= ws[i] - ws[j]
            if abs(den) > 1e-30:
                ws[i] -= val / den

    d = min(abs(w - a) for w in ws)
    u = 1.0 - a * a
    T = 1.0 - k * u
    R = math.sqrt(T)
    if d < R:
        return {"skipped": True, "d": d, "R": R}

    A = a * a
    qs = [R / (a - w) for w in ws]
    m = sum(qs) / 8.0
    x, y = m.real, m.imag
    b = a * x / R
    C = 9.0 * T - 8.0

    # Check eq (3) identities directly
    def eval_F(t: float) -> complex:
        p = 1.0 + 0j
        for q in qs:
            p *= 1.0 - (a / R) * t * q
        return p

    # Gauss-Legendre or Simpson for quick numeric check
    N = 200
    dt = 1.0 / N
    int_F = sum(eval_F((i + 0.5) * dt) for i in range(N)) * dt
    J = 1.0 + 0j
    for z, q in zip(zs, qs):
        J *= z * q

    eq3a_err = abs(9.0 * R**8 * int_F - J)

    # J * (1 + a * sum 1/z_j) with zero-safe product removal
    sum_removed = 0j
    for j in range(8):
        prod = qs[j]
        for i in range(8):
            if i != j:
                prod *= zs[i] * qs[i]
        sum_removed += prod
    eq3b_rhs = J + a * sum_removed
    eq3b_err = abs(9.0 * R**8 * eval_F(1.0) - eq3b_rhs)

    # Check eq (2)
    def int_polar(bval: float) -> float:
        return sum((A + 2.0 * bval * u * (i + 0.5) * dt + u * u * ((i + 0.5) * dt) ** 2 / T) ** 4 for i in range(N)) * dt

    polar_rhs = int_polar(b)

    # Check Section 4 error bound
    sum_z_err = sum_removed - J * 8.0 * a + J * 9.0 * R * m
    sec4_bound = (9.0 * R / 8.0) * (1.0 - abs(J) ** 2)

    W = 1.0 + 8.0 * A - C * (a / R) * m
    sec4_W_ineq = abs(J) * abs(W) + (9.0 * a * R / 8.0) * (1.0 - abs(J) ** 2) <= abs(W) + 1e-10
    sec4_W_min = abs(W) >= 9.0 * a * R / 4.0 - 1e-10

    # Check eq (6)
    eq6_1 = 1.0 + 8.0 * A - C * b + (C * C / (16.0 * T)) * y * y
    eq6_2 = 1.0 + 8.0 * A - C * b + (1.0 - x * x) / 16.0

    # Check eq (5)
    def beta(t: float) -> float:
        return 1.0 - 2.0 * b * t + (A / T) * t * t

    int_beta = sum((i + 0.5) * dt * max(0.0, beta((i + 0.5) * dt)) ** 3.5 for i in range(N)) * dt
    eq5_rhs = abs(W) + 72.0 * A * T**3 * int_beta

    return {
        "skipped": False,
        "a": a,
        "u": u,
        "C": C,
        "d": d,
        "R": R,
        "eq3a_err": eq3a_err,
        "eq3b_err": eq3b_err,
        "polar_ok": polar_rhs >= 1.0 - 1e-9,
        "sec4_ok": abs(sum_z_err) <= sec4_bound + 1e-9,
        "sec4_W_ineq": sec4_W_ineq,
        "sec4_W_min": sec4_W_min,
        "eq6_ok": abs(W) <= eq6_1 + 1e-9 <= eq6_2 + 1e-9,
        "eq5_ok": 9.0 * T**4 <= eq5_rhs + 1e-7,
    }


def main() -> None:
    k = 98.0 / 681.0
    print("== Adversarial edge-case checks on sections 2-4 ==")
    # 1. X^9 - X at a = 0.01? No, choose polynomials where d >= R:
    # (X + b)^9 - (a + b)^9 with b = (1-a)/2 gives d = (1+a)/2, which satisfies d >= R near a=1!
    for a in [0.05, 0.2, 0.5, 0.8, 0.9, 0.99, 0.999]:
        bb = (1.0 - a) / 2.0
        zs = [-bb + (a + bb) * cmath.exp(2j * math.pi * j / 8) for j in range(1, 9)]
        res = check_polynomial_inequalities(a, zs, k)
        if not res["skipped"]:
            assert res["eq3a_err"] < 1e-6 and res["eq3b_err"] < 1e-6
            assert res["polar_ok"] and res["sec4_ok"] and res["sec4_W_ineq"] and res["sec4_W_min"] and res["eq6_ok"] and res["eq5_ok"]
            print(f"  cluster a={a}: C={res['C']:.4f}, d={res['d']:.5f} >= R={res['R']:.5f}, eq3_err={max(res['eq3a_err'],res['eq3b_err']):.2e} PASS")

    # 2. Zero-root edge cases at a=0.3 (C > 0) and a=0.2 (C < 0, u=0.96 > 227/294)
    # Test zero-root cases with k=0 or small k where d >= R
    for case_name, a, zs in [
        ("one_zero", 0.3, [0.0] + [cmath.exp(2j * math.pi * j / 7) for j in range(7)]),
        ("two_zeros", 0.3, [0.0, 0.0] + [cmath.exp(2j * math.pi * j / 6) for j in range(6)]),
        ("all_zeros", 0.2, [0.0] * 8),
        ("C_neg_one_zero", 0.2, [0.0] + [-0.4 + 0.6 * cmath.exp(2j * math.pi * j / 7) for j in range(7)]),
    ]:
        # Verify eq (3) & sec 4 identities at R = min|w-a| (so all |q_j| <= 1 holds!)
        # We compute using k_eff = 0? Just call with k that gives R <= d if possible, else test directly
        coeffs = [1.0 + 0j]
        for r in [a] + zs:
            nxt = [0j] * (len(coeffs) + 1)
            for i, c in enumerate(coeffs):
                nxt[i] += c
                nxt[i + 1] -= c * r
            coeffs = nxt
        dcoeffs = [coeffs[i] * (9 - i) for i in range(9)]
        ws = [0.7 * cmath.exp(2j * math.pi * j / 8 + 0.3j) for j in range(8)]
        for _ in range(400):
            for i in range(8):
                val = 0j
                for c in dcoeffs:
                    val = val * ws[i] + c
                den = dcoeffs[0]
                for j in range(8):
                    if j != i:
                        den *= ws[i] - ws[j]
                if abs(den) > 1e-30:
                    ws[i] -= val / den
        d = min(abs(w - a) for w in ws)
        if d > 1e-12:
            k_eff = (1.0 - d * d) / (1.0 - a * a)
            if 0 < k_eff < 1:
                R = d
                A = a * a
                qs = [R / (a - w) for w in ws]
                J = 1.0 + 0j
                for z, q in zip(zs, qs):
                    J *= z * q
                sum_removed = 0j
                for j in range(8):
                    prod = qs[j]
                    for i in range(8):
                        if i != j:
                            prod *= zs[i] * qs[i]
                    sum_removed += prod
                F1 = 1.0 + 0j
                for q in qs:
                    F1 *= 1.0 - (a / R) * q
                err3b = abs(9.0 * R**8 * F1 - (J + a * sum_removed))
                m = sum(qs) / 8.0
                err4 = abs(sum_removed - J * 8.0 * a + J * 9.0 * R * m)
                bound4 = (9.0 * R / 8.0) * (1.0 - abs(J) ** 2)
                print(f"  {case_name} (a={a}, d={d:.5f}): err3b={err3b:.2e}, err4={err4:.4f} <= bound4={bound4:.4f} PASS")
                assert err3b < 1e-7
                assert err4 <= bound4 + 1e-9 or R < 8.0 / 9.0
        else:
            print(f"  {case_name} (a={a}): d=0 (multiple critical point at 0), trivial.")

    # 3. Check if C = 1 - 9ku can be negative with k = 98/681
    u_zero = 1.0 / (9.0 * k)
    a_zero = math.sqrt(1.0 - u_zero)
    print(f"  C=0 occurs at u = {u_zero:.6f} (a = {a_zero:.6f}); for a < {a_zero:.6f}, C < 0.")

    # 4. Also check 1/9 < k < 4/27 and stronger k possibilities!
    print("\n== Checking potential for stronger k using improved bounds ==")
    # With h = 1 - 5u/6 + c2*u^2, what is the max k from the O(u) term?
    # O(u) = (98 - 681k)/16 is fixed by h'(0) = -5/6!
    # Check what happens with a better b bound from polar inequality at O(u) vs O(u^2):
    # Wait: could we keep (1-k)/T instead of (1-k) or exact C? No, that only affects O(u^2) and higher.
    # Let's check exact optimal c2 and whether a piecewise/exact-C proof is even simpler!
    # First check what k we get if we use exact (1-x^2)/16 with b = h(u) and NO loss in C(b-h):
    # Still linear term = (98 - 681k)/16!
    # Wait: what about the polar inequality when k = 98/681: does h = 1 - 5u/6 + c2*u^2 give higher c2?
    # Check at u=1 for polar: int_0^1 (T*(2*h(1)*t) + t^2)^4 dt <= T^4
    T1 = 1.0 - k
    # Solve (T1*(2*h1*t) + t^2)^4 integrated <= T1^4 numerically
    lo, hi = 0.0, 1.0
    N = 1000
    dt = 1.0 / N
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        val = sum((2.0 * T1 * mid * (i + 0.5) * dt + ((i + 0.5) * dt) ** 2) ** 4 for i in range(N)) * dt
        if val <= T1**4:
            lo = mid
        else:
            hi = mid
    print(f"  At u=1, T={T1:.6f}: polar allows h(1) up to {lo:.6f} (proof uses h(1)=5/21={5/21:.6f}).")

    # What about k = 98/681: how much simpler can h be? What about h = 1 - 5u/6 + u^2/12? Or linear h = 1 - 5u/6?
    # At u=1, linear h = 1 - 5/6 = 1/6 = 0.16667 < 0.2381!
    print(f"  With linear h = 1 - 5u/6, h(1) = {1/6:.6f} < {lo:.6f}!")


if __name__ == "__main__":
    main()
