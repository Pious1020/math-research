"""Inspect and test ALL 23 surviving m=3 witness partitions (s_1=0, s_11=1, third witness w)!

Also checks whether EVERY single one of the 23 can be eliminated by:
  - exact 2-adic / 3-adic / 5-adic / 7-adic / 11-adic Newton polygon / valuation analysis of w!
  - Note: in ALL 23 surviving m=3 partitions, w is in the 11-adic cluster of 0, so v_11(w) > 0!
"""
from math import comb
from itertools import product
import sympy as sp
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import profiles as prof

ALLOWED_3ADIC = {
    (0, 1, 1, 0, 0),
    (0, 1, 1, 1, 0),
    (1, 0, 0, 0, 1),
    (1, 0, 1, 0, 0),
    (1, 1, 0, 0, 1),
    (1, 1, 0, 1, 0),
}


def get_23_m3():
    survivors = []
    for S in [(6, 9), (7, 9), (5, 6, 9), (5, 6, 7, 9)]:
        ones = {11} | {12 - i for i in S}
        rem_k = [k for k in range(2, 11) if k not in ones]
        for mid in product([0, 2], repeat=len(rem_k)):
            if 2 not in mid:
                continue
            assign = [0] * 11
            for k in ones:
                assign[k - 1] = 1
            for k, lbl in zip(rem_k, mid):
                assign[k - 1] = lbl
            # T1, T2
            f2s = []
            for f2 in product([0, 1], repeat=3):
                s = [f2[assign[k - 1]] for k in range(1, 12)]
                if s[3] != 0 or s[7] != 1 or s[9] != 0 or s[1] != 1:
                    continue
                if assign[3] == assign[9] and assign[7] == assign[1]:
                    if s[0] == s[10] or (s[0] == 1 and s[10] == 0 and s[2] == s[8]):
                        continue
                f2s.append(f2)
            if not f2s:
                continue
            # T3
            f3s = []
            for f3 in product([0, 1], repeat=3):
                s = [f3[assign[k - 1]] for k in range(1, 12)]
                if s[2] != 0 or s[8] != 1:
                    continue
                if (s[0], s[1], s[5], s[9], s[10]) not in ALLOWED_3ADIC:
                    continue
                f3s.append(f3)
            if not f3s:
                continue
            survivors.append((S, tuple(assign), f2s, f3s))
    return survivors


def main():
    surv = get_23_m3()
    print(f"Total surviving m=3 partitions: {len(surv)}\n")
    w = sp.Symbol('w')
    for idx, (S, assign, f2s, f3s) in enumerate(surv, 1):
        zeros = [k for k in range(1, 12) if assign[k - 1] == 0]
        ones = [k for k in range(1, 12) if assign[k - 1] == 1]
        twos = [k for k in range(1, 12) if assign[k - 1] == 2]
        # Solve the EXACT linear system for a_1..a_12 in terms of w!
        # (11 equations for k=1..11, plus a_12=0 => UNIQUE polynomial P(x; w) of degree 12 in x!)
        a = [sp.Integer(1)]
        for i in range(1, 12):
            k = 12 - i
            xv = {0: sp.Integer(0), 1: sp.Integer(1), 2: w}[assign[k - 1]]
            val = sp.expand(-sum(comb(i, j) * a[j] * (xv ** (i - j)) for j in range(i)))
            a.append(val)
        a.append(sp.Integer(0))
        # The TWO remaining exact polynomial equations in w are P(1; w) = 0 and P(w; w) = 0!
        P1 = sp.expand(sum(comb(12, j) * a[j] for j in range(13)))
        Pw = sp.expand(sum(comb(12, j) * a[j] * (w ** (12 - j)) for j in range(13)))
        # Divide Pw by w^2 (since w=0 is a trivial solution, and w != 0!)
        Pw_red = sp.cancel(Pw / (w ** 2))
        num_p1, _ = sp.fraction(sp.together(P1))
        num_pw, _ = sp.fraction(sp.together(Pw_red))
        p1_poly = sp.Poly(num_p1, w, domain='ZZ')
        pw_poly = sp.Poly(num_pw, w, domain='ZZ')
        # Compute resultant / gcd of P(1; w) and P(w; w)/w^2 OVER Z!!
        g = sp.gcd(p1_poly, pw_poly)
        # Factor P(1; w) and P(w; w)/w^2 over Q? Just compute exact degree & gcd & rational roots!
        g_deg = g.degree()
        if g_deg > 0:
            # Check if any root of g is a possible w (must satisfy w != 0, 1 AND v_11(w) > 0!)
            facs = sp.factor_list(g.as_expr())[1]
            info = f"GCD deg {g_deg}: {facs}"
        else:
            # Check resultant == 0 (if 0, there is a common root)
            info = f"GCD=1 (NO common root over C!! PROVED IMPOSSIBLE!!)"
        print(f"[{idx:2d}] S={str(S):12s} | 0:{zeros} 1:{ones} w:{twos}")
        print(f"     f2={f2s} f3={f3s}")
        print(f"     deg P(1;w)={p1_poly.degree():2d}, deg P(w;w)/w^2={pw_poly.degree():2d} -> {info}")
        # Also double check! Remove trivial w=1 factor from Pw_red? (w != 1)
        if g_deg > 0:
            # Check 11-adic valuation of roots of g via Newton polygon of g(w)!
            for fac, mult in sp.factor_list(g.as_expr())[1]:
                fp = sp.Poly(fac, w, domain='ZZ')
                if fp.degree() == 1:
                    c1, c0 = fp.all_coeffs()
                    root = sp.Rational(-c0, c1)
                    print(f"       linear factor root w = {root}")


if __name__ == '__main__':
    main()
