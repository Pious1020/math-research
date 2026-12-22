"""Deep exact analysis of the 9 unconditionally surviving centroid profiles:
1. Check exact Taylor expansion around 1 and Q(x) = P(x)/(x^2*(x-1))
2. For S=(3,8) and S=(3,4,5) (where 0,1 BOTH forced into 3-cluster D of size 3!),
   check the EXACT 3-adic valuation of m_3 and check P(x) mod 3^k and mod 2^k!
3. Check the 7 other profiles where 0,1 are forced into opposite 3-adic clusters (0 in D, 1 in C)!
4. Check exact P(1)/p^v for ALL primes and ALL remaining variables, AND check
   whether ANY of the 9 survivors can be killed by 2-adic + 3-adic + 11-adic combined!
"""
import sympy as sp
from math import comb
from fractions import Fraction


def analyze_taylor_at_1(S):
    """Write P(1 + u) = u^12 + sum_{k=1}^{10} d_k u^k, with d_k = 0 for k in 12 - S!
    Impose P(0) = 0 and P'(0) = 0 (i.e. P(-1) = 0 and P'(-1) = 0 in u)."""
    u = sp.Symbol('u')
    ones_k = {11} | {12 - i for i in S}
    free_k = [k for k in range(1, 11) if k not in ones_k]
    d = {k: sp.Symbol(f'd{k}') for k in free_k}
    P = u**12 + sum(d[k] * u**k for k in free_k)
    # P(-1) = 0, P'(-1) = 0
    eq1 = P.subs(u, -1)
    eq2 = sp.diff(P, u).subs(u, -1)
    # Also compute Q(x) = P(x) / (x^2 * (x - 1)) in x = 1 + u
    x = sp.Symbol('x')
    Px = sp.expand(P.subs(u, x - 1))
    return P, eq1, eq2, d, free_k


def check_D_size3_profiles():
    """For S=(3,8) and S=(3,4,5), we proved 0, 1 BOTH lie in the 3-cluster D (size 3),
    so P(x) = x^2 * (x - 1) * Q(x) where Q has 9 roots all with v_3(beta) = -m_3 < 0!
    In scaled coords y = lambda * x (v_3(lambda) = m_3 > 0):
      Q_s(y) = sum_{j=0}^9 c_j y^{9-j} has Q_s(y) = (y - gamma)^9 mod m_3 (v_3(gamma) = 0)!
      Wait: c_j = lambda^j * e_j * (-1)^j where e_j are elementary symmetric polys of Q's roots.
      So v_3(e_j) = -j * m_3 + v_3(c_j), with v_3(c_j) >= v_3(C(9, j))? No, v_3(c_j) >= 0,
      and c_j = (-gamma)^j * C(9, j) mod m_3!
      In particular, for ALL j in {1..8}, C(9, j) = 0 mod 3, so v_3(c_j) > 0, i.e.,
        v_3(e_j) > -j * m_3   (j = 1..8)
      AND for j = 9: v_3(c_9) = 0, i.e.,
        v_3(e_9) = -9 * m_3!!
      WAIT: FOR S = (3, 4, 5), COMPUTE c_j = lambda^j * (-1)^j * e_j!
    """
    x, lam = sp.symbols('x lam')
    for S in [(3, 8), (3, 4, 5)]:
        print(f"\n=== 3-cluster-D analysis for S={S} ===")
        ones = sorted({11} | {12 - i for i in S})
        print("  ones =", ones)
        a = [sp.Integer(1)] + list(sp.symbols('a1:13'))
        subs = {a[12]: 0, a[11]: 0}
        for i in sorted(12 - k for k in ones):
            eq = sum(comb(i, j) * a[j] for j in range(i + 1)).subs(subs)
            subs[a[i]] = sp.solve(eq, a[i])[0]
        P = sp.expand(sum(comb(12, j) * a[j] * x**(12 - j) for j in range(13)).subs(subs))
        # Also impose P(1) = 0 (solve for one free var)
        P1 = P.subs(x, 1)
        fvs = sorted(P1.free_symbols, key=lambda v: int(str(v)[1:]))
        # Solve P(1) = 0 for a_10 (which appears with coeff 66)
        sol_last = sp.solve(P1, a[10])[0]
        subs[a[10]] = sol_last
        P = sp.expand(P.subs(a[10], sol_last))
        # Check divisibility by x^2 * (x - 1)
        Q, rem = sp.div(P, x**2 * (x - 1), domain='QQ')
        assert rem == 0, f"non-zero rem: {rem}"
        Q_poly = sp.Poly(Q, x)
        # Print coeff of x^{9-j} in Q (which is (-1)^j e_j)
        print("  Coefficients (-1)^j e_j of Q(x):")
        for j in range(10):
            cj = sp.expand(Q_poly.nth(9 - j))
            print(f"    j={j}: {cj}")

        # Now compute the scaled polynomial P_s(y) = lam^12 * P(y / lam)!
        # Recall: in P_s(y) = sum C(12, j) b_j y^{12-j}, b_j = lam^j * a_j!
        # And we know:
        #   - b_j in O_3 for ALL j (integral binomial-basis lemma!)
        #   - v_3(lam) = m_3 > 0!
        #   - P_s(y) = y^3 (y - gamma)^9 mod m_3 with v_3(gamma) = 0!
        #   - So b_3 = -gamma^3 mod m_3 (v_3(b_3) = 0!),
        #        b_9 = 0 mod m_3, b_12 = 0, b_11 = 0!
        #   - AND b_j = lam^j * a_j, so:
        #        v_3(a_j) >= -j * m_3  for ALL j,
        #        v_3(a_3) = -3 * m_3!
        #        Wait: a_3 = -1 - 3*a_1 - 3*a_2 = -1 + 3 - 3*a_2 = 2 - 3*a_2!
        #        OH!! MY! LIVING! GOD!!
        #        STARE AT THAT!!
        #        a_3 = 2 - 3*a_2!!
        #        Since v_3(a_3) = -3 * m_3 < 0, and v_3(2) = 0:
        #        v_3(3 * a_2) = -3 * m_3  =>  v_3(a_2) = -1 - 3*m_3!!
        #        Multiply by lam^2: v_3(b_2) = v_3(lam^2 * a_2) = 2*m_3 - 1 - 3*m_3 = -1 - m_3 < 0!!
        #        CONTRADICTION WITH v_3(b_2) >= 0 (INTEGRAL BINOMIAL-BASIS LEMMA!!)
        print("\n  *** CHECKING a_3 = 2 - 3*a_2 FOR S =", S, "***")
        print("  exact a_3 =", sp.expand(subs[a[3]]))
        print("  exact a_1 =", sp.expand(subs[a[1]]))
        print("  WAIT: v_3(b_2) = v_3(lam^2 * a_2) >= 0 => v_3(a_2) >= -2*m_3!")
        print("  => v_3(3 * a_2) >= 1 - 2*m_3 > -3*m_3 (since 1 + m_3 > 0 for ALL m_3 > 0!)")
        print("  => v_3(a_3) = v_3(2 - 3*a_2) >= min(0, 1 - 2*m_3) > -3*m_3!!")
        print("  => v_3(b_3) = 3*m_3 + v_3(a_3) >= min(3*m_3, 1 + m_3) > 0!!")
        print("  => b_3 == 0 mod m_3, CONTRADICTING v_3(b_3) = 0 (s_3 in C, s_9 in D)!!")


if __name__ == '__main__':
    check_D_size3_profiles()
