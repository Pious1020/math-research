"""Check exact O(u) limit of (2)+(4)/(5)/(6), and test whether a stronger k > 98/681
can be obtained from the same framework or from a simple modification (e.g. quadratic polar bound
or Tao-style weighted/shifted origin inequality).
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


def check_limits_of_polar_and_origin() -> None:
    print("== 1. Exact O(u) coefficient at q_j = e^{i*theta} ==")
    # With k, u small, b = 1 - (5/6)u, x = b/alpha, y = sqrt(1-x^2), m = x+iy
    # Check proof's origin bound (5)+(6) vs un-weakened (4)
    for k in [98/681, 37/255, 0.146, 0.15]:
        u = 1e-4
        a = math.sqrt(1 - u)
        T = 1 - k * u
        R = math.sqrt(T)
        alpha = a / R
        b = 1 - (5/6) * u
        x = b / alpha
        y = math.sqrt(max(0.0, 1 - x * x))
        m = complex(x, y)
        C = 9 * T - 8
        W = 1 + 8 * a * a - C * alpha * m
        N = 1000
        dt = 1.0 / N
        lhs_vec = 0j
        rhs_abs = 0.0
        for i in range(N):
            t = (i + 0.5) * dt
            term = 8 * alpha**2 * t * (m**2) * (1 - alpha * t * m)**7
            lhs_vec += term * dt
            rhs_abs += abs(term) * dt
        # Exact (4): 1 <= |1 - lhs_vec| + rhs_abs, and |1 - lhs_vec| <= |W|/(9T^4)
        # Triangle bound (5): 1 <= |W|/(9T^4) + rhs_abs
        gap_eq5 = (abs(W) / (9 * T**4) + rhs_abs - 1.0) / u
        gap_eq4_vec = (abs(W) / (9 * T**4) - abs(1.0 - lhs_vec)) / u
        # Note: if gap_eq5 < 0, (5) gives contradiction!
        # If gap_eq4_vec < 0, even (4) gives contradiction for q_j = e^{i*theta}!
        print(f"  k={k:.6f}: (eq5 - 1)/u = {gap_eq5:+.5f}, (|W|/9T^4 - |1-int|)/u = {gap_eq4_vec:+.5f}")

    print("\n== 2. Check exact origin numerator when using k = 1/7 (simpler fraction?) with linear h ==")
    for k_try in [Fraction(1, 7), Fraction(14, 100), Fraction(13, 100), Fraction(1, 8)]:
        pol_num, org_num = ex.build_with_h(k_try, [Fraction(1), Fraction(-5, 6)])
        P = ac.poly_shift_div_u(pol_num, 3)
        O = ac.poly_shift_div_u(org_num, 1)  # linear term > 0!
        qP = ac.mobius_transform(P, Fraction(0), Fraction(1))
        qO = ac.mobius_transform(O, Fraction(0), Fraction(1))
        minP = min(float(ac.poly_eval(P, Fraction(i, 200))) for i in range(201))
        minO = min(float(ac.poly_eval(O, Fraction(i, 200))) for i in range(201))
        print(f"  k={k_try}={float(k_try):.5f}: degP={ac.poly_deg(P)} minP={minP:.4f} qP>0:{all(c>0 for c in qP)} | degO={ac.poly_deg(O)} minO={minO:.4f} qO>0:{all(c>0 for c in qO)}")


def check_stronger_polar_or_origin() -> None:
    print("\n== 3. Can we improve (6) or (2) to get k > 98/681? ==")
    # Check: in eq (4), we bounded sum_j q_j^2 prod_{i!=j} (1 - alpha t q_i)
    # by taking |.| inside the integral.
    # For q_j = e^{i*theta}, theta = sqrt(c*u) with c = 2/3 + k:
    # Let's check the EXACT angle of q_j^2 (1 - alpha t q_j)^7 vs constant!
    # Wait: ALSO check the angle of the polar integral (2) when all q_j = e^{i*theta}!
    # Actually what if we ALSO optimize k directly using Tao's inequality for a SMALL finite gap?
    # Let's check if (2) + (4) with exact |q_j| <= 1 allows a slightly smaller alpha? No, polar fixes alpha >= 5/6!
    # WAIT: CHECK IF WE CAN GET A BETTER BOUND ON Re(m) FROM POLAR BY USING THE REAL/COMPLEX PHASE
    # No, at q_j = e^{i*theta} with theta = sqrt((2/3+k)u),
    # Im(a + (u/R) t e^{i*theta}) = (u/R) t theta = O(u^{3/2}), squared is O(u^3).
    # WAIT: WHAT ABOUT CHECKING THE ACTUAL MAXIMUM OF (1 - d_p(a)^2)/(1 - a^2)
    # FOR THE PROOF'S OWN EXPLICIT BOUNDARY CASE (all |q_j| = 1)?
    # Even simpler: check the polar inequality with a SECOND derivative (at a) or Jensen?
    # NO, wait: what about substituting (2) with b = 1 - alpha*u into the *exact* real part of (3)?
    # Wait: remember from `explore.py`:
    #   k = 98/681 = 0.143906...
    #   k = 37/255 = 0.145098... (without B = (1-x^2)/16!)
    # WAIT: WHAT ABOUT A *NON-LINEAR* BOUND d_p(a)^2 < 1 - k_1 u - k_2 u^2?
    # OR A *BIGGER* k > 98/681 via:
    #   In (5), we used: 9 T^4 <= |W| + 72 A T^3 int_0^1 t beta(t)^(7/2) dt.
    #   Notice: if y = 0, |W| = 1 + 8A - Cb (NO y^2/16 term!), so at u->0 we get k <= 37/255!
    #   And if y > 0, we have b = alpha x = alpha sqrt(1 - y^2 - ...),
    #   which gives a *coupled* (x, y) system.
    # WAIT: In the coupled (x, y) system, we CAN test whether at k = 0.145 (or 0.15) there is ANY (x, y)
    # in the unit disk satisfying BOTH (2) AND (5)+(6)!
    # Let's check!!
    for k in [98/681, 0.1445, 0.145, 0.1451, 0.146]:
        u = 1e-4
        a = math.sqrt(1 - u)
        T = 1 - k * u
        R = math.sqrt(T)
        alpha = a / R
        # Test s in [0, 1] where x^2 + y^2 <= 1; worst case is x^2 + y^2 = 1?
        # Wait: for fixed b = alpha*x, increasing y^2 increases |W|! So worst case is y^2 = 1 - x^2.
        # And polar requires b >= 1 - (5/6)u + O(u^2).
        # Let b = 1 - (5/6)u:
        b = 1 - (5/6) * u
        x = b / alpha
        y2 = max(0.0, 1 - x * x)
        C = 9 * T - 8
        # eq (6)
        W_ub = 1 + 8 * a * a - C * b + (C * C / (16 * T)) * y2
        # exact beta integral
        N = 1000
        dt = 1.0 / N
        int_b = 0.0
        for i in range(N):
            t = (i + 0.5) * dt
            bet = 1 - 2 * b * t + (a * a / T) * t * t
            int_b += t * (bet ** 3.5) * dt
        slack_u = (9 * T**4 - W_ub - 72 * a * a * T**3 * int_b) / u
        print(f"  k={k:.6f}: (9T^4 - W_ub - 72AT^3 int beta^(7/2))/u = {slack_u:+.6f}")


def check_alpha_variation_with_x_and_polar_improvement() -> None:
    print("\n== 4. Check: can we bound sum q_j^2 prod(1-alpha t q_i) in (4) using Re/Im? ==")
    # Wait: remember in (4), we bounded |F'(t) + 8*alpha*m*F(t)| by alpha^2*t * sum |q_j|^2 prod |1-alpha*t*q_i|
    # using e_7(s) <= 8 * (mean s^2)^(7/2).
    # For a DIFFERENT inequality in (4), what about:
    #   Let F(t) = prod (1 - alpha t q_j).
    #   At u=0, alpha=1, q_j=1, F(t)=(1-t)^8.
    #   Notice F'(t) + 8 F(t) = -8 t (1-t)^7.
    #   Wait: 9 int_0^1 (1-t)^8 dt = 1 = J.
    #   AND 9 F(1) = 0, so F(1) + 8 int F = 8/9!
    #   So at q_j = 1, EVERY inequality in (3)-(6) is EXACT at u = 0!
    #   WAIT: What about at O(u) when q_j = e^{i*theta} vs q_j = e^{±i*theta}?
    #   We just saw at q_j = e^{i*theta}:
    #     Let's check the DIFFERENCE between |1 - lhs_vec| and |W|/9T^4?
    #     Wait: we want |1 - lhs_vec| <= |W|/9T^4, which is:
    #       1 - |W|/9T^4 <= |1 - lhs_vec|? No, triangle gives 1 - rhs_abs <= |1 - lhs_vec| <= |W|/9T^4!
    #     When all q_j = e^{i*theta}, is rhs_abs MUCH LARGER than 1 - |1 - lhs_vec|?
    #     YES, let's check that number! Earlier it printed (|W|/9T^4 - |1-int|)/u!
    #     If (|W|/9T^4 - |1-int|)/u > 0, that means even the UN-weakened (4) fails at q_j=e^{i*theta}.
    #     No, WAIT! For a contradiction we want the RHS of (4) to be < 1, i.e., |W|/9T^4 + rhs_abs < 1!
    pass


def check_polynomial_slack_at_98_681() -> None:
    """Check if we can improve the bound to 1 - kappa*u - c*u^2 or check best exact fraction > 98/681?"""
    print("\n== 5. Check nonlinear improvement d_p(a)^2 < 1 - (98/681)u - c*u^2 ==")
    # With k(u) = 98/681 + c*u, T = 1 - (98/681)u - c*u^2!
    # Because the O(u) term of O(u) is ZERO at k = 98/681, and the O(u^2) term of O(u) is > 0 (min O ~ 0.255!),
    # we can ADD a positive c*u^2 term to 1 - R^2!!
    # Let's check how big c can be!
    u = [Fraction(0), Fraction(1)]
    k0 = Fraction(98, 681)
    for c in [Fraction(1, 200), Fraction(1, 100), Fraction(1, 50), Fraction(1, 30), Fraction(1, 25), Fraction(1, 20)]:
        T = [Fraction(1), -k0, -c]  # 1 - k0*u - c*u^2
        A = [Fraction(1), Fraction(-1)]
        C = ac.poly_sub(ac.poly_scale(T, Fraction(9)), [Fraction(8)])  # 1 - 9*k0*u - 9*c*u^2
        # Check T - C^2 >= 0 on [0, 1]:
        T_minus_C2 = ac.poly_sub(T, ac.poly_pow(C, 2))
        # Check min(T - C^2) for u in (0, 1]
        min_TC2 = min(float(ac.poly_eval(T_minus_C2, Fraction(i, 100))) for i in range(1, 101))
        # Check min T > 64/81
        min_T = float(ac.poly_eval(T, Fraction(1)))
        # Quick numeric check of origin gap using O's exact formula with k(u) = k0 + c*u
        # (Using exact bounds: A/T <= 1 - (1 - k0 - c)*u, wait: A/T = (1-u)/(1-k0*u-c*u^2) = 1 - (1-k0-c*u)*u/T <= 1 - (1-k0)*u + c*u^2!)
        h = [Fraction(1), Fraction(-5, 6), Fraction(1, 14)]
        one_minus_h = ac.poly_sub([Fraction(1)], h)
        # Check polar at u=1 and grid
        min_pol = float("inf")
        min_org = float("inf")
        for i in range(1, 101):
            uu = i / 100.0
            TT = 1.0 - float(k0) * uu - float(c) * uu * uu
            AA = 1.0 - uu
            CC = 9.0 * TT - 8.0
            hh = 1.0 - (5.0 / 6.0) * uu + (1.0 / 14.0) * uu * uu
            # Polar
            N = 200
            dt = 1.0 / N
            ipol = sum((TT * (AA + 2 * hh * uu * (j + 0.5) * dt) + uu * uu * ((j + 0.5) * dt) ** 2) ** 4 for j in range(N)) * dt
            pol_val = (TT**4 - ipol) / (uu**3)
            min_pol = min(min_pol, pol_val)
            # Origin (using exact max(0, -CC) for -C(b-h) <= max(0, -C)(1-h))
            W_val = 1.0 + 8.0 * AA - CC * hh + max(0.0, -CC) * (1.0 - hh)
            B_val = (1.0 - hh * hh * TT / AA) / 16.0
            # Exact beta integral
            ibet = sum((j + 0.5) * dt * (1.0 - 2 * hh * (j + 0.5) * dt + (AA / TT) * ((j + 0.5) * dt) ** 2) ** 3.5 for j in range(N)) * dt
            org_val = (9.0 * TT**4 - W_val - B_val - 72.0 * AA * TT**3 * ibet) / (uu**2)
            min_org = min(min_org, org_val)
        print(f"  c={str(c):>5} ({float(c):.4f}): minT={min_T:.4f} (>{64/81:.4f}), min(T-C^2)={min_TC2:.4f}, min_pol/u^3={min_pol:.4f}, min_org/u^2={min_org:.4f}")


def main() -> None:
    check_limits_of_polar_and_origin()
    check_stronger_polar_or_origin()
    check_polynomial_slack_at_98_681()


if __name__ == "__main__":
    main()
