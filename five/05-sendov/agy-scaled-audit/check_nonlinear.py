"""Check the exact nonlinear strengthening d_p(a)^2 < 1 - (98/681)u - c*u^2
and verify that 98/681 is the sharp linear coefficient of the (2)+(5)+(6) method.
"""
from __future__ import annotations

from fractions import Fraction
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_check as ac


def check_sharp_linear_coeff() -> None:
    print("== Sharp linear coefficient of (2)+(5)+(6) as u -> 0 ==")
    # With h(u) = 1 - alpha*u, polar requires alpha >= 5/6 (exact at u->0).
    # In exact rational arithmetic, the u^1 coeff of (9T^4 - W_0 - B - A*T^3*J_*) is:
    #   (153 - 66*alpha - 681*k) / 16
    # Verify numerically with high accuracy (Simpson rule, small u = 1e-3, N = 2000)
    for k in [98/681, 0.144, 0.145]:
        for u in [1e-2, 1e-3]:
            a = math.sqrt(1 - u)
            T = 1 - k * u
            A = 1 - u
            C = 9 * T - 8
            b = 1 - (5/6) * u
            x2 = b * b * T / A
            y2 = max(0.0, 1 - x2)
            W_ub = 1 + 8 * A - C * b + (C * C / (16 * T)) * y2
            # Simpson integration for t * beta(t)^(7/2)
            N = 2000
            dt = 1.0 / N
            s = 0.0
            for i in range(N + 1):
                t = i * dt
                w = 1.0 if (i == 0 or i == N) else (4.0 if i % 2 == 1 else 2.0)
                bet = max(0.0, 1 - 2 * b * t + (A / T) * t * t)
                s += w * t * (bet ** 3.5)
            int_b = s * dt / 3.0
            val = (9 * T**4 - W_ub - 72 * A * T**3 * int_b) / u
            expected = (98 - 681 * k) / 16
            print(f"  k={k:.6f}, u={u:.0e}: exact(5)+(6)/u = {val:+.6f}  (theory u->0: {expected:+.6f})")


def check_nonlinear_c_u2(c_val: Fraction, h_coeffs: list[Fraction]) -> tuple[bool, bool, str]:
    """Certify d_p(a)^2 < 1 - (98/681)u - c*u^2 using the exact same proof structure!"""
    k0 = Fraction(98, 681)
    u = [Fraction(0), Fraction(1)]
    T = [Fraction(1), -k0, -c_val]  # 1 - k0*u - c*u^2
    A = [Fraction(1), Fraction(-1)]
    C = ac.poly_sub(ac.poly_scale(T, Fraction(9)), [Fraction(8)])  # 1 - 9*k0*u - 9*c*u^2
    h = ac.poly_trim(h_coeffs)
    one_minus_h = ac.poly_sub([Fraction(1)], h)
    s_poly = ac.poly_shift_div_u(one_minus_h, 1)  # (1 - h)/u

    # Check scalar facts for k(u) = k0 + c*u on [0, 1]:
    # 1. T(1) > 64/81
    T1 = ac.poly_eval(T, Fraction(1))
    # 2. (1 - k0 - c)^4 > 1/9 (origin a=0!)
    # 3. T - C^2 >= 0 on [0, 1]:
    #    T - C^2 = (1 - T)(81T - 64) = u(k0 + c*u)(17 - 81k0*u - 81c*u^2)
    #    Sufficient: 81*(k0 + c) < 17!
    # 4. C + (9k0 + 9c - 1)u^4 >= 0? Actually let's use exact:
    #    C = 1 - 9*k0*u - 9*c*u^2 >= -(9*k0 + 9*c - 1)*u^4?
    #    Check derivative at u=1: -9k0 - 18c + 4(9k0 + 9c - 1) = 27k0 + 18c - 4 < 0
    #    (holds for c < (4 - 27*k0)/18 = (26/227)/18 = 13/2043 ~ 0.00636)
    #    OR simply use -(9k0 + 9c - 1)*u^3 which holds for MUCH larger c!
    #    Check C + M*u^3 with M = 9*(k0 + c) - 1:
    #    Value at u=1 is 0. Deriv = -9k0 - 18cu + 3Mu^2. At u=1: -9k0 - 18c + 27k0 + 27c - 3 = 18k0 + 9c - 3 < 0!
    #    (holds for c < (3 - 18k0)/9 = 1/3 - 2k0 ~ 0.0455!)
    #    And since u <= 1, derivative is convex in u? Wait: d^2/du^2 = -18c + 6Mu = 6(Mu - 3c).
    #    At u=0: deriv = -9k0 < 0. At u=1: deriv = 18k0 + 9c - 3 < 0.
    #    For a convex-ish quadratic in u, max on [0,1] is at an endpoint! (Since 6M > 0, it IS convex!)
    M = 9 * (k0 + c_val) - 1
    assert M > 0
    assert 18 * k0 + 9 * c_val - 3 < 0
    assert 81 * (k0 + c_val) < 17
    assert T1 > Fraction(64, 81)
    assert T1 ** 4 > Fraction(1, 9)

    # A/T = (1 - u)/(1 - k0*u - c*u^2) = 1 - u*(1 - k0 - c*u)/T
    # Since 0 < T <= 1 and 1 - k0 - c*u > 0 (since k0 + c < 1),
    #   A/T <= 1 - u*(1 - k0 - c*u) = 1 - (1 - k0)*u + c*u^2!
    # And T/A = 1 + u*(1 - k0 - c*u)/(1 - u) >= 1 + u*(1 - k0 - c*u)!
    t = ac.biv_t()
    one_minus_t = ac.biv_sub(ac.biv_const([Fraction(1)]), t)
    Y = ac.biv_pow(one_minus_t, 2)
    # 1 - 2*h*t + (1 - (1-k0)*u + c*u^2)*t^2 = (1-t)^2 + u*t*(2*(1-h)/u - (1 - k0 - c*u)*t)
    one_minus_k_poly = [Fraction(1) - k0, -c_val]
    d = ac.biv_mul(t, ac.biv_sub(ac.biv_scale(ac.biv_const(s_poly), Fraction(2)), ac.biv_mul(ac.biv_const(one_minus_k_poly), t)))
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

    # W_0 using C >= -M*u^3
    W_0 = ac.poly_add(
        ac.poly_sub(ac.poly_add([Fraction(1)], ac.poly_scale(A, Fraction(8))), ac.poly_mul(C, h)),
        ac.poly_mul(ac.poly_scale(ac.poly_pow(u, 3), M), one_minus_h),
    )
    B = ac.poly_scale(
        ac.poly_sub([Fraction(1)], ac.poly_mul(ac.poly_pow(h, 2), ac.poly_add([Fraction(1)], ac.poly_mul(u, one_minus_k_poly)))),
        Fraction(1, 16),
    )
    origin_num = ac.poly_sub(
        ac.poly_sub(ac.poly_sub(ac.poly_scale(ac.poly_pow(T, 4), Fraction(9)), W_0), B),
        ac.poly_mul(ac.poly_mul(A, ac.poly_pow(T, 3)), J_star),
    )

    P = ac.poly_shift_div_u(polar_num, 3)
    O = ac.poly_shift_div_u(origin_num, 2)
    qP = ac.mobius_transform(P, Fraction(0), Fraction(1))
    qO_l = ac.mobius_transform(O, Fraction(0), Fraction(1, 2))
    qO_r = ac.mobius_transform(O, Fraction(1, 2), Fraction(1))
    pol_ok = all(x > 0 for x in qP)
    org_ok = all(x > 0 for x in qO_l) and all(x > 0 for x in qO_r)
    minP = min(float(ac.poly_eval(P, Fraction(i, 100))) for i in range(101))
    minO = min(float(ac.poly_eval(O, Fraction(i, 100))) for i in range(101))
    info = f"degP={ac.poly_deg(P)} minP={minP:.4f} qP>0:{pol_ok} | degO={ac.poly_deg(O)} minO={minO:.4f} split>0:{org_ok}"
    return pol_ok, org_ok, info


def main() -> None:
    check_sharp_linear_coeff()
    print("\n== Testing exact nonlinear strengthening: d_p(a)^2 < 1 - (98/681)u - c*u^2 ==")
    h_orig = [Fraction(1), Fraction(-5, 6), Fraction(1, 14)]
    for c_val in [Fraction(1, 500), Fraction(1, 200), Fraction(1, 100), Fraction(1, 50), Fraction(1, 30)]:
        try:
            pol_ok, org_ok, info = check_nonlinear_c_u2(c_val, h_orig)
            print(f"  c={str(c_val):>5} ({float(c_val):.4f}): {info}")
        except AssertionError as e:
            print(f"  c={str(c_val):>5}: assertion failed")

    # Try slightly higher h_2 (like 1/12 or 1/13) with c = 1/100 or 1/50?
    print("\n== Testing c*u^2 with tuned h = 1 - 5u/6 + u^2/den ==")
    for c_val in [Fraction(1, 50), Fraction(1, 40), Fraction(1, 30), Fraction(1, 25)]:
        for den in [12, 13, 14, 15, 16]:
            pol_ok, org_ok, info = check_nonlinear_c_u2(c_val, [Fraction(1), Fraction(-5, 6), Fraction(1, den)])
            if pol_ok and org_ok:
                print(f"  PASS c={c_val} ({float(c_val):.4f}), h=1-5u/6+u^2/{den}: {info}")


if __name__ == "__main__":
    main()
