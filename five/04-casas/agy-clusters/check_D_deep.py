"""Exact 3-adic analysis of S = (3, 8) and S = (3, 4, 5) with 0, 1 both in D (size 3),
where we just proved m_3 >= 1 (in fact m_3 = 1 if s_2 in C, m_3 > 1 if s_2 in D)!

Also checks:
  - What about the 3-adic valuation of s_k - 1 for k in ones?
  - Exact Newton polygon of P(x) and Q(x) = P(x)/(x^2*(x-1))!
  - Check ALL 48 profiles for the same-cluster m_3 >= 1 / m_2 >= 1 mechanism!
"""
import sympy as sp
from math import comb
from itertools import product


def check_3adic_D_exact(S):
    """For S with 0, 1 in D (s1=0, s9=1, s11=1), check exact recurrence for b_j = lam^j a_j."""
    print(f"\n=== EXACT 3-adic D-cluster (size 3) check for S={S} ===")
    ones = sorted({11} | {12 - i for i in S})
    # Check ALL allowed 3-adic residue patterns (s_1=0, s_9=0, s_11=0, s_3=1)
    # Use coords where D=0 (size 3), C=1 (size 9): so s_3 = 1, s_9 = 0!
    allowed = []
    for bits in product([0, 1], repeat=11):
        if bits[2] != 1 or bits[8] != 0:  # s3=1 in C, s9=0 in D
            continue
        if bits[0] != 0 or any(bits[k - 1] != 0 for k in ones):
            continue
        t = {12 - k: bits[k - 1] for k in range(1, 12)}
        t[12] = 0
        am = [1]
        for i in range(1, 13):
            am.append((-sum(comb(i, j) * am[j] * (t[i] ** (i - j)) for j in range(i))) % 3)
        # Check P(1) = 0 mod 9 (since s3 = 1 is exact in C, s9 = 0, s0 = 0 exact in D!)
        # Swap formula: in (s3=1, s9=0) coords, a9 = -sum_{j<9} C(9,j) a_j, a3=0, a12=0!
        # Let's check exact P(1) mod 9 directly!
        if am[3] == 0 and am[9] == 2 and am[12] == 0:
            allowed.append((bits, am))
    # Filter by exact P(1) mod 9 (with s3=1, s9=0, s0=0)!
    a_sym = [sp.Integer(1)] + list(sp.symbols('a1:13'))
    subs = {a_sym[3]: 0, a_sym[12]: 0}
    eq_s3 = sum(comb(9, j) * a_sym[j] for j in range(10))
    subs[a_sym[9]] = sp.solve(eq_s3, a_sym[9])[0]
    P1_sym = sp.expand(sum(comb(12, j) * a_sym[j] for j in range(13)).subs(subs))
    poly = sp.Poly(P1_sym, *sorted(P1_sym.free_symbols, key=lambda v: int(str(v)[1:])))
    fvs = list(poly.gens)
    print("  P(1) mod 9 in (s3=1, s9=0) coords:",
          [( [str(fvs[idx]) for idx, e in enumerate(m) if e], int(c) % 9 )
           for m, c in poly.terms() if int(c) % 9 != 0])
    # Notice P(1) mod 9 only depends on a1, a2, a6, a10, a11 mod 3!
    filtered = []
    for bits, am in allowed:
        val = 0
        for m, c in poly.terms():
            r = int(c) % 9
            if r:
                term = r
                for idx, e in enumerate(m):
                    if e:
                        vi = int(str(fvs[idx])[1:])
                        term = (term * (am[vi] ** e)) % 9
                val = (val + term) % 9
        if val == 0:
            filtered.append((bits, am))
    print(f"  WAIT: careful! above used a_j mod 3 inside 3*a_j, check exact mod 9!")
    # Compute exact mod 3 of (P(1) - 0) / 3!
    # Wait: check divisibility of P1_sym by 3:
    all_div3 = all(int(c) % 3 == 0 for c in poly.coeffs())
    print("  All coeffs of P(1) div by 3?", all_div3)
    if all_div3:
        terms_3 = [( [str(fvs[idx]) for idx, e in enumerate(m) if e], (int(c) // 3) % 3 )
                   for m, c in poly.terms() if (int(c) // 3) % 3 != 0]
        print("  P(1)/3 mod 3 =", terms_3)
        filtered = []
        for bits, am in allowed:
            val = 0
            for m, c in poly.terms():
                r = (int(c) // 3) % 3
                if r:
                    term = r
                    for idx, e in enumerate(m):
                        if e:
                            vi = int(str(fvs[idx])[1:])
                            term = (term * (am[vi] ** e)) % 3
                    val = (val + term) % 3
            if val == 0:
                filtered.append((bits, am))
    print(f"  Survivors: {len(filtered)}")
    # Print forced s_k
    for k in range(1, 12):
        vals = set(b[k - 1] for b, _ in filtered)
        if len(vals) == 1:
            print(f"    FORCED s_{k} = {vals.pop()} (0=D, 1=C)")
    # Print forced b_j mod 3
    for j in range(1, 13):
        vals = set(am[j] for _, am in filtered)
        if len(vals) == 1:
            print(f"    FORCED b_{j} = {vals.pop()} mod m_3")
    # Print sample
    for b, am in filtered[:6]:
        print(f"    pat={''.join(map(str, b))}  s2={b[1]} s6={b[5]} s10={b[9]}  b10={am[10]} b9={am[9]}")


def check_m3_eq_1_deep(S):
    """For S=(3,8) and S=(3,4,5), check b_j mod 3 AND mod 9 when m_3 = 1 (lam = 3*u)!
    Remember: in original coords (s1=0, s_k=1 for k in ones),
      a_j = lam^{-j} * b_j,  with  b_j in O_3!
      And we have exact D^{[k]} P_s(lam) = 0 for all k in ones!
    """
    print(f"\n=== Checking m_3 = 1 (lam = 3*u, v_3(u)=0) for S={S} ===")
    ones = sorted({11} | {12 - i for i in S})
    u = sp.Symbol('u')
    lam = 3 * u
    b = [sp.Integer(1)] + list(sp.symbols('b1:13'))
    # Exact equations: b_12 = 0, b_11 = 0, b_1 = -lam = -3*u
    # And for each k in ones: sum_{j=0}^{12-k} C(12-k, j) b_j lam^{12-k-j} = 0
    # And P_s(lam) = 0!
    subs = {b[12]: 0, b[11]: 0}
    for k in sorted(ones, reverse=True):
        i = 12 - k
        eq = sum(comb(i, j) * b[j] * (lam ** (i - j)) for j in range(i + 1)).subs(subs)
        subs[b[i]] = sp.expand(sp.solve(eq, b[i])[0])
        print(f"  k={k:2d} (i={i:2d}): b_{i} = {subs[b[i]]}")
    # Also P_s(lam) / 3^3 = 0 (since v_3(220*lam^3*b9) = 3)!
    Ps_lam = sp.expand(sum(comb(12, j) * b[j] * (lam ** (12 - j)) for j in range(13)).subs(subs))
    # Divide by 27!
    q = sp.expand(Ps_lam / 27)
    print("  P_s(3u) / 27 mod 3:")
    fvs = sorted(q.free_symbols, key=lambda v: str(v))
    poly = sp.Poly(q, *fvs)
    for m, c in poly.terms():
        r = int(c) % 3
        if r:
            vstr = '*'.join(f"{fvs[i]}^{e}" if e > 1 else str(fvs[i]) for i, e in enumerate(m) if e)
            print(f"    + {r} * {vstr}")


if __name__ == '__main__':
    for S in [(3, 8), (3, 4, 5)]:
        check_3adic_D_exact(S)
        check_m3_eq_1_deep(S)
