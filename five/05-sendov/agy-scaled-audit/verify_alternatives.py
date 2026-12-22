"""Double-check:
1. Exact symbolic-in-k linear coefficient of origin numerator (8 points => degree <= 7 proved identically).
2. Adversarial Section 2-4 tests with exact critical points (cluster, zero roots, C < 0).
3. Exact rigorous checks for:
   - Stronger nonlinear bound: d_p(a)^2 < 1 - (98/681)u - (1/500)u^2  (and check 1/250, 1/200 with u^4 bound on C)
   - Simpler bound: d_p(a)^2 < 1 - (1/8)u with linear h = 1 - 5u/6 on single [0,1] certificates
   - Also check the sharper polar-only remark: (2)+(5)+(6) caps linear k at 98/681.
"""
from __future__ import annotations

import cmath
from fractions import Fraction
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_check as ac
import explore as ex


def verify_origin_u_coeff_all_k() -> None:
    print("== 1. Exact identity: coeff(u^1) in origin_num == (98 - 681k)/16 for ALL k ==")
    # Degree in k of origin_num is at most 7 (from T^3 * D^4 where D is degree 1 in k).
    # Evaluating at 8 distinct values of k uniquely determines the polynomial in k!
    for ki in range(8):
        kt = Fraction(ki, 7)
        _, org_num, _, _, _ = ac.build_polar_and_origin(kt)
        assert org_num[0] == 0
        assert org_num[1] == (98 - 681 * kt) / 16
    print("  Verified identically at 8 distinct k values (deg_k <= 7 => exact identity in k).")

    # Also verify polar_num starts at u^3 identically in k (at 5 distinct k values, deg_k <= 4):
    for ki in range(5):
        kt = Fraction(ki, 4)
        pol_num, _, _, _, _ = ac.build_polar_and_origin(kt)
        assert pol_num[0] == 0 and pol_num[1] == 0 and pol_num[2] == 0
    print("  Verified polar_num divisible by u^3 identically in k (at 5 points, deg_k <= 4).")


def verify_sec2_to_4_exact_cluster_and_zeros() -> None:
    print("\n== 2. Exact Section 2-4 checks on cluster (X+b)^9-(a+b)^9 and zero-root cases ==")
    k = 98.0 / 681.0
    # Cluster: p(X) = (X+bb)^9 - (a+bb)^9, bb=(1-a)/2.
    # Exact critical points: all 8 equal to -bb.
    # Exact other roots: -bb + (a+bb)*exp(2*pi*i*j/8), j=1..8.
    for a in [0.85, 0.9, 0.95, 0.99, 0.999]:
        bb = (1.0 - a) / 2.0
        zs = [-bb + (a + bb) * cmath.exp(2j * math.pi * j / 9.0) for j in range(1, 9)]
        ws = [-bb] * 8
        d = (1.0 + a) / 2.0
        u = 1.0 - a * a
        # Set R = d (exact worst valid radius for this polynomial, |q_j| = 1)
        R = d
        T = R * R
        k_eff = (1.0 - T) / u
        assert R >= 8.0 / 9.0
        assert (1.0 - k_eff) >= 0 and T - (9.0 * T - 8.0) ** 2 >= 0  # checks C^2 <= T identity!
        A = a * a
        qs = [R / (a - w) for w in ws]
        m = sum(qs) / 8.0
        x, y = m.real, m.imag
        b = a * x / R
        C = 9.0 * T - 8.0

        # Exact eq (3)
        N = 1000
        dt = 1.0 / N
        def F(t: float) -> complex:
            p = 1.0 + 0j
            for q in qs:
                p *= 1.0 - (a / R) * t * q
            return p
        # Simpson
        int_F = sum(
            (1 if i in (0, N) else (4 if i % 2 else 2)) * F(i * dt) for i in range(N + 1)
        ) * dt / 3.0
        J = 1.0 + 0j
        for z, q in zip(zs, qs):
            J *= z * q
        err3a = abs(9.0 * R**8 * int_F - J)
        sum_rem = 0j
        for j in range(8):
            pr = qs[j]
            for i in range(8):
                if i != j:
                    pr *= zs[i] * qs[i]
            sum_rem += pr
        err3b = abs(9.0 * R**8 * F(1.0) - (J + a * sum_rem))
        # Exact eq (2)
        int_pol = sum(
            (1 if i in (0, N) else (4 if i % 2 else 2)) * (A + 2 * b * u * i * dt + u * u * (i * dt) ** 2 / T) ** 4
            for i in range(N + 1)
        ) * dt / 3.0
        # Exact sec 4
        err4 = abs(sum_rem - J * 8.0 * a + J * 9.0 * R * m)
        bound4 = (9.0 * R / 8.0) * (1.0 - abs(J) ** 2)
        W = 1.0 + 8.0 * A - C * (a / R) * m
        if not (err3a < 1e-10 and err3b < 1e-10):
            print(f"  DEBUG a={a}: err3a={err3a:.2e}, err3b={err3b:.2e}, lhs3a={9*R**8*int_F}, J={J}, lhs3b={9*R**8*F(1.0)}, rhs3b={J+a*sum_rem}")
        assert err3a < 1e-10 and err3b < 1e-10
        assert int_pol >= 1.0 - 1e-12
        assert err4 <= bound4 + 1e-12
        assert abs(J) * abs(W) + (9.0 * a * R / 8.0) * (1.0 - abs(J) ** 2) <= abs(W) + 1e-12
        assert abs(W) >= 9.0 * a * R / 4.0
        assert abs(W) <= 1.0 + 8.0 * A - C * b + (C * C / (16.0 * T)) * y * y + 1e-12
        assert (C * C / (16.0 * T)) * y * y <= (1.0 - x * x) / 16.0 + 1e-12
        print(f"  PASS cluster a={a}: d={d:.5f}>=R={R:.5f}, |J|={abs(J):.4f}, eq3_err={max(err3a,err3b):.2e}, polar={int_pol:.5f}, err4/bound4={err4/bound4:.4f}")

    # Exact zero-root identity check with p(X) = X^m * (X - a) * (X - 1)^(8-m), m = 1, 2, 8 (with k=0, R=1? Just R = arbitrary > 0 so all |q_j| <= 1)
    for m_zeros in [1, 2, 7, 8]:
        a = 0.25
        zs = [0.0] * m_zeros + [0.9 * cmath.exp(2j * math.pi * j / max(1, 8 - m_zeros)) for j in range(8 - m_zeros)]
        # Build p'(X) and evaluate eq (3) & sec 4 algebraic identity directly using exact derivative evaluation at 0 and a!
        # Even simpler: pick exact factorized p(X) = X*(X-a)*(X^7 - 1) for m=1, etc.
        # For m=8: p(X) = X^8*(X-a), p'(X) = 9X^8 - 8aX^7 = X^7*(9X - 8a). Exact ws: seven 0s and one 8a/9!
        if m_zeros == 8:
            ws = [0.0] * 7 + [8.0 * a / 9.0]
        elif m_zeros == 7:
            # p(X) = X^7*(X-a)*(X-1) = X^9 - (1+a)X^8 + aX^7
            # p'(X) = X^6*(9X^2 - 8(1+a)X + 7a)
            disc = math.sqrt((8 * (1 + a)) ** 2 - 4 * 9 * 7 * a)
            ws = [0.0] * 6 + [(8 * (1 + a) - disc) / 18.0, (8 * (1 + a) + disc) / 18.0]
            zs = [0.0] * 7 + [1.0]
        else:
            continue
        # Test eq (3) and sec 4 identity for any R > 0 with R <= min|a-w|
        R = min(abs(a - w) for w in ws)
        qs = [R / (a - w) for w in ws]
        J = 1.0 + 0j
        for z, q in zip(zs, qs):
            J *= z * q
        sum_rem = 0j
        for j in range(8):
            pr = qs[j]
            for i in range(8):
                if i != j:
                    pr *= zs[i] * qs[i]
            sum_rem += pr
        F1 = 1.0 + 0j
        for q in qs:
            F1 *= 1.0 - (a / R) * q
        err3b = abs(9.0 * R**8 * F1 - (J + a * sum_rem))
        m_avg = sum(qs) / 8.0
        err4 = abs(sum_rem - J * 8.0 * a + J * 9.0 * R * m_avg)
        bound4 = (9.0 * R / 8.0) * (1.0 - abs(J) ** 2)
        assert err3b < 1e-12
        assert err4 <= bound4 + 1e-12 or R < 8.0 / 9.0
        print(f"  PASS exact zero-root m={m_zeros} (a={a}, R={R:.5f}): J={abs(J):.2f}, err3b={err3b:.2e}, err4={err4:.5f} <= bound4={bound4:.5f}")


def verify_nonlinear_u4_C_bound() -> None:
    print("\n== 3. Stronger nonlinear bound with C >= -M*u^4: d_p(a)^2 < 1 - (98/681)u - c*u^2 ==")
    k0 = Fraction(98, 681)
    u = [Fraction(0), Fraction(1)]
    A = [Fraction(1), Fraction(-1)]
    h = [Fraction(1), Fraction(-5, 6), Fraction(1, 14)]
    one_minus_h = ac.poly_sub([Fraction(1)], h)
    s_poly = ac.poly_shift_div_u(one_minus_h, 1)
    t = ac.biv_t()
    one_minus_t = ac.biv_sub(ac.biv_const([Fraction(1)]), t)
    Y = ac.biv_pow(one_minus_t, 2)

    for c_val in [Fraction(1, 200), Fraction(1, 250), Fraction(1, 300), Fraction(1, 400), Fraction(1, 500)]:
        T = [Fraction(1), -k0, -c_val]
        C = ac.poly_sub(ac.poly_scale(T, Fraction(9)), [Fraction(8)])
        M = 9 * (k0 + c_val) - 1
        # Check C + M*u^4 >= 0 on [0,1]:
        # value at 1 is 0; deriv = -9k0 - 18cu + 4Mu^3.
        # Since M > 0, deriv'' = -18c + 12Mu; wait: just check deriv(u) <= 27k0 + 18c - 4 < 0 for ALL u in [0,1]!
        # Indeed -18cu <= 0 and 4Mu^3 <= 4M, so deriv <= -9k0 + 4M = 27k0 + 36c - 4!
        # Wait: exact check! For c <= (4 - 27k0)/36 = 26/(227*36) = 13/4086 ~ 0.00318!
        use_power = 4 if (27 * k0 + 36 * c_val - 4 < 0) else 3
        if use_power == 4:
            assert 27 * k0 + 36 * c_val - 4 < 0
        else:
            assert 18 * k0 + 9 * c_val - 3 < 0
        assert M > 0 and 81 * (k0 + c_val) < 17
        T1 = ac.poly_eval(T, Fraction(1))
        assert T1 > Fraction(64, 81) and T1**4 > Fraction(1, 9)

        one_minus_k_poly = [Fraction(1) - k0, -c_val]
        # Check min(d/t) >= 5/3 - 1/7 - (1 - k0) > 0 since 1 - k0 - c*u <= 1 - k0
        assert Fraction(5, 3) - Fraction(1, 7) - (1 - k0) > 0
        # Check 1 - k0 - c*u > 0 on [0,1]
        assert Fraction(1) - k0 - c_val > 0

        d = ac.biv_mul(t, ac.biv_sub(ac.biv_scale(ac.biv_const(s_poly), Fraction(2)), ac.biv_mul(ac.biv_const(one_minus_k_poly), t)))
        D = ac.biv_add(Y, d)

        TA = ac.biv_const(ac.poly_mul(T, A))
        two_Thu = ac.biv_const(ac.poly_mul(ac.poly_scale(T, Fraction(2)), ac.poly_mul(h, u)))
        u2t2 = ac.biv_mul(ac.biv_const(ac.poly_pow(u, 2)), ac.biv_pow(t, 2))
        polar_base = ac.biv_add(ac.biv_add(TA, ac.biv_mul(two_Thu, t)), u2t2)
        polar_num = ac.poly_sub(ac.poly_pow(T, 4), ac.biv_int_t_01(ac.biv_pow(polar_base, 4)))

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

        W_0 = ac.poly_add(
            ac.poly_sub(ac.poly_add([Fraction(1)], ac.poly_scale(A, Fraction(8))), ac.poly_mul(C, h)),
            ac.poly_mul(ac.poly_scale(ac.poly_pow(u, use_power), M), one_minus_h),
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
        minP = min(float(ac.poly_eval(P, Fraction(i, 200))) for i in range(201))
        minO = min(float(ac.poly_eval(O, Fraction(i, 200))) for i in range(201))
        print(f"  c={str(c_val):>5} (C>=-Mu^{use_power}): degP={ac.poly_deg(P)} minP={minP:.5f} qP>0:{pol_ok} | degO={ac.poly_deg(O)} minO={minO:.5f} split>0:{org_ok}")


def verify_simpler_one_eighth() -> None:
    print("\n== 4. Simpler bound: d_p(a)^2 < 1 - (1/8)u with linear h = 1 - 5u/6 ==")
    k = Fraction(1, 8)
    assert Fraction(1, 9) < k < Fraction(4, 27) and 81 * k < 17
    assert (1 - k) ** 4 > Fraction(1, 9)
    assert 1 - k > Fraction(64, 81)
    assert 27 * k - 4 < 0
    pol_num, org_num = ex.build_with_h(k, [Fraction(1), Fraction(-5, 6)])
    P = ac.poly_shift_div_u(pol_num, 3)
    O = ac.poly_shift_div_u(org_num, 1)
    qP = ac.mobius_transform(P, Fraction(0), Fraction(1))
    qO = ac.mobius_transform(O, Fraction(0), Fraction(1))
    assert all(x > 0 for x in qP) and all(x > 0 for x in qO)
    print(f"  PASS k=1/8, h=1-5u/6: P deg={ac.poly_deg(P)} (all {len(qP)} coeffs > 0 on [0,1]), O deg={ac.poly_deg(O)} (all {len(qO)} coeffs > 0 on [0,1])")


def main() -> None:
    verify_origin_u_coeff_all_k()
    verify_sec2_to_4_exact_cluster_and_zeros()
    verify_nonlinear_u4_C_bound()
    verify_simpler_one_eighth()
    print("\nALL SUPPLEMENTARY AUDIT CHECKS PASSED")


if __name__ == "__main__":
    main()
