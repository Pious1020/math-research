"""Explore cleaner (simpler h / lower degree) and stronger (larger k > 98/681) versions
of five/05-sendov/proof.md section 6.
"""
from __future__ import annotations

from fractions import Fraction
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_check as ac


def build_with_h(k: Fraction, h_coeffs: list[Fraction]):
    """Build polar_num and origin_num for a general polynomial h(u) with h(0)=1, h'(0)=-5/6."""
    u = [Fraction(0), Fraction(1)]
    T = [Fraction(1), -k]
    A = [Fraction(1), Fraction(-1)]
    C = [Fraction(1), -9 * k]
    h = ac.poly_trim(h_coeffs)
    one_minus_h = ac.poly_sub([Fraction(1)], h)

    # Compute d(u, t) such that 1 - 2*h*t + (1 - (1-k)*u)*t^2 == (1-t)^2 + u*d
    # Since h(0)=1, (1 - h(u)) / u is a polynomial!
    s_poly = ac.poly_shift_div_u(one_minus_h, 1)  # (1 - h)/u
    t = ac.biv_t()
    one_minus_t = ac.biv_sub(ac.biv_const([Fraction(1)]), t)
    Y = ac.biv_pow(one_minus_t, 2)
    d = ac.biv_mul(t, ac.biv_sub(ac.biv_scale(ac.biv_const(s_poly), Fraction(2)), ac.biv_scale(t, Fraction(1) - k)))
    D = ac.biv_add(Y, d)

    # Polar numerator
    TA = ac.biv_const(ac.poly_mul(T, A))
    two_Thu = ac.biv_const(ac.poly_mul(ac.poly_scale(T, Fraction(2)), ac.poly_mul(h, u)))
    u2t2 = ac.biv_mul(ac.biv_const(ac.poly_pow(u, 2)), ac.biv_pow(t, 2))
    polar_base = ac.biv_add(ac.biv_add(TA, ac.biv_mul(two_Thu, t)), u2t2)
    polar_int = ac.biv_int_t_01(ac.biv_pow(polar_base, 4))
    polar_num = ac.poly_sub(ac.poly_pow(T, 4), polar_int)

    # Origin numerator
    P0 = ac.biv_pow(one_minus_t, 7)
    P1 = ac.biv_scale(ac.biv_mul(ac.biv_pow(one_minus_t, 5), d), Fraction(7, 2))
    P2 = ac.biv_scale(ac.biv_mul(ac.biv_pow(one_minus_t, 3), ac.biv_pow(d, 2)), Fraction(35, 8))
    D_bound = ac.biv_scale(ac.biv_mul(ac.biv_pow(D, 3), ac.biv_add(ac.biv_const([Fraction(1)]), D)), Fraction(1, 2))
    P3 = ac.biv_sub(ac.biv_sub(ac.biv_sub(D_bound, P0), P1), P2)
    interp = ac.biv_add(
        ac.biv_add(P0, ac.biv_mul(ac.biv_const(u), P1)),
        ac.biv_add(ac.biv_mul(ac.biv_const(ac.poly_pow(u, 2)), P2), ac.biv_mul(ac.biv_const(ac.poly_pow(u, 3)), P3)),
    )
    J_star = ac.poly_scale(ac.biv_int_t_01(ac.biv_mul(t, interp)), Fraction(72))

    # W_0 using C >= -(9k-1)u^4 (valid for 1/9 <= k <= 4/27)
    W_0 = ac.poly_add(
        ac.poly_sub(ac.poly_add([Fraction(1)], ac.poly_scale(A, Fraction(8))), ac.poly_mul(C, h)),
        ac.poly_mul(ac.poly_scale(ac.poly_pow(u, 4), 9 * k - 1), one_minus_h),
    )
    B = ac.poly_scale(
        ac.poly_sub([Fraction(1)], ac.poly_mul(ac.poly_pow(h, 2), [Fraction(1), Fraction(1) - k])),
        Fraction(1, 16),
    )
    origin_num = ac.poly_sub(
        ac.poly_sub(ac.poly_sub(ac.poly_scale(ac.poly_pow(T, 4), Fraction(9)), W_0), B),
        ac.poly_mul(ac.poly_mul(A, ac.poly_pow(T, 3)), J_star),
    )
    return polar_num, origin_num


def test_h_choice(label: str, k: Fraction, h_coeffs: list[Fraction]) -> None:
    pol_num, org_num = build_with_h(k, h_coeffs)
    P = ac.poly_shift_div_u(pol_num, 3)
    O = ac.poly_shift_div_u(org_num, 2)
    qP = ac.mobius_transform(P, Fraction(0), Fraction(1))
    qO = ac.mobius_transform(O, Fraction(0), Fraction(1))
    qO_l = ac.mobius_transform(O, Fraction(0), Fraction(1, 2))
    qO_r = ac.mobius_transform(O, Fraction(1, 2), Fraction(1))
    minP_val = min(float(ac.poly_eval(P, Fraction(i, 200))) for i in range(201))
    minO_val = min(float(ac.poly_eval(O, Fraction(i, 200))) for i in range(201))
    print(f"--- {label} (k={k}={float(k):.6f}) ---")
    print(f"  deg(P)={ac.poly_deg(P)}, minP={minP_val:.5f}, all_qP>0: {all(c > 0 for c in qP)}")
    print(f"  deg(O)={ac.poly_deg(O)}, minO={minO_val:.5f}, all_qO[0,1]>0: {all(c > 0 for c in qO)}, split[0,1/2]&[1/2,1]>0: {all(c>0 for c in qO_l) and all(c>0 for c in qO_r)}")


def check_stronger_k_real_part_and_origin() -> None:
    print("\n== Testing whether 98/681 can be beaten by tightening origin (4)/(6) ==")
    # For a given k, compute the exact O(u) gap in the origin inequality
    # when all q_j = e^(i*theta) with theta = sqrt((2/3 + k) * u),
    # and compare triangle inequality |F'(t)+8amF(t)| vs |int_0^1 (F'(t)+8amF(t)) dt|!
    import math
    for k in [98/681, 0.145, 0.15, 0.16, 0.2]:
        u = 1e-4
        a = math.sqrt(1 - u)
        T = 1 - k * u
        R = math.sqrt(T)
        alpha = a / R
        # Exact b from polar inequality:
        # 1 <= int_0^1 (A + 2but + u^2t^2/T)^4 dt
        # At leading order b = 1 - (5/6) u
        b = 1 - (5/6) * u
        x = min(1.0, b / alpha)
        y = math.sqrt(max(0.0, 1 - x * x))
        m = complex(x, y)
        # W = 1 + 8A - C*alpha*m
        C = 9 * T - 8
        W = 1 + 8 * a * a - C * alpha * m
        # 1 - W/(9T^4)
        diff = 1 - W / (9 * T**4)
        # Integral of -8*alpha^2*t*q^2*(1-alpha*t*q)^7 with q = m (modulus 1)
        N = 1000
        dt = 1.0 / N
        lhs_vec = 0j
        rhs_abs = 0.0
        for i in range(N):
            t = (i + 0.5) * dt
            term = 8 * alpha**2 * t * (m**2) * (1 - alpha * t * m)**7
            lhs_vec += term * dt
            rhs_abs += abs(term) * dt
        # Actually |F(1)+8am int F| <= |W|/(9T^4), and F(1)+8am int F = 1 - lhs_vec
        # So we need |1 - lhs_vec| <= |W|/(9T^4)
        lhs_mod = abs(1 - lhs_vec)
        rhs_mod = abs(W) / (9 * T**4)
        # Proof's bound: 1 - rhs_abs <= rhs_mod
        proof_gap = (1 - rhs_mod - rhs_abs) / u
        actual_gap = (lhs_mod - rhs_mod) / u
        print(f"  k={k:.5f}: proof_gap/u = {proof_gap:+.4f}, actual |1-int|-|W|/(9T^4) /u = {actual_gap:+.4f}")


def check_stronger_k_real_part_analytic() -> None:
    """Compute exact O(u) coefficient of |1 - int| - |W|/(9T^4) for q_j = e^{i*theta}."""
    print("\n== Analytic O(u) check for polar+origin at q_j = e^{i*theta} ==")
    # With q_j = e^{i*theta}, theta = sqrt(c*u), c = 2/3 + k:
    # 1 - F(1) - 8*alpha*m*int F = 8*alpha^2 * int_0^1 t * e^{2i*theta} * (1 - alpha*t*e^{i*theta})^7 dt.
    # Let I(u) = int_0^1 8*t*(1-t)^7 dt = 1/9.
    # What is the O(u) term of 1 - |1 - I(u)| vs |W|/(9T^4)?
    # Better: compute with exact finite u = 1e-3 and u = 1e-4 to see convergence!
    import math
    for u in [1e-2, 1e-3, 1e-4]:
        k = 98/681
        a = math.sqrt(1 - u)
        T = 1 - k * u
        R = math.sqrt(T)
        alpha = a / R
        b = 1 - (5/6)*u
        x = b / alpha
        y = math.sqrt(1 - x*x)
        m = complex(x, y)
        C = 9 * T - 8
        W = 1 + 8 * a * a - C * alpha * m
        N = 400
        dt = 1.0 / N
        lhs_vec = 0j
        for i in range(N):
            t = (i + 0.5) * dt
            lhs_vec += 8 * alpha**2 * t * (m**2) * (1 - alpha * t * m)**7 * dt
        # Notice also the imaginary part of lhs_vec!
        print(f"  u={u:.0e}: 1-lhs_vec = {1-lhs_vec:.6e}, W/(9T^4) = {W/(9*T**4):.6e}, (|1-lhs_vec|-|W|/(9T^4))/u = {(abs(1-lhs_vec)-abs(W)/(9*T**4))/u:+.4f}")


def main() -> None:
    k = Fraction(98, 681)
    # 1. Original h = 1 - 5u/6 + u^2/14
    test_h_choice("original", k, [Fraction(1), Fraction(-5, 6), Fraction(1, 14)])
    # 2. Simpler linear h = 1 - 5u/6!
    test_h_choice("linear h=1-5u/6", k, [Fraction(1), Fraction(-5, 6)])
    # 3. Try h = 1 - 5u/6 + u^2/16, 1/20, 1/24
    for den in [15, 16, 18, 20, 24]:
        test_h_choice(f"quad h=1-5u/6+u^2/{den}", k, [Fraction(1), Fraction(-5, 6), Fraction(1, den)])
    # 4. Try slightly smaller k with linear h = 1 - 5u/6 and SINGLE [0,1] certificate for both!
    for k_try in [Fraction(1, 7), Fraction(98, 681), Fraction(14, 100), Fraction(13, 100)]:
        test_h_choice(f"linear h, k={k_try}", k_try, [Fraction(1), Fraction(-5, 6)])

    check_stronger_k_real_part_and_origin()
    check_stronger_k_real_part_analytic()


if __name__ == "__main__":
    main()
