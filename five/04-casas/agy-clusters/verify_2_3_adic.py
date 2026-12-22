"""Rigorous verification of 2-adic (8,4) and 3-adic (9,3) cluster laws
and automated discovery of ALL higher-order p-adic (mod p^m) witness obstructions
for degree-12 Casas-Alvero polynomials.
"""
import sympy as sp
from math import comb
from itertools import product


def verify_2adic_s2_s10():
    """Symbolically verify the 2-adic identity for s4=0, s8=1."""
    a = [sp.Integer(1)] + list(sp.symbols('a1:13'))
    # Impose s4 = 0 (a8 = 0), s0 = 0 (a12 = 0)
    subs = {a[8]: 0, a[12]: 0}
    # Impose s8 = 1 (D^[8] P(1) / C(12,4) = 0)
    eq_s8 = sum(comb(4, j) * a[j] for j in range(5))
    a4_expr = sp.solve(eq_s8, a[4])[0]
    subs[a[4]] = a4_expr
    print("a4 =", a4_expr)

    # Compute P(1) after substituting a4, a8, a12
    P1 = sp.expand(sum(comb(12, j) * a[j] for j in range(13)).subs(subs))
    print("P(1) =", P1)
    # Reduce every coefficient mod 4!
    P1_poly = sp.Poly(P1, *a[1:12])
    terms_mod4 = []
    for mon, coeff in P1_poly.terms():
        c = int(coeff) % 4
        if c != 0:
            terms_mod4.append((mon, c))
    print("P(1) mod 4 terms:", [( [f'a{i+1}^{e}' for i, e in enumerate(m) if e], c ) for m, c in terms_mod4])
    # Also check exact P(1) - (2 + 66*a10) has all coeffs divisible by 4!
    diff = sp.Poly(sp.expand(P1 - (2 + 66 * a[10])), *a[1:12])
    all_div4 = all(int(c) % 4 == 0 for c in diff.coeffs())
    print("Exact identity: all coeffs of P(1) - (2 + 66*a10) div by 4?", all_div4)
    if all_div4:
        print("Quotient (P(1) - 2 - 66*a10) / 4 =", sp.expand((P1 - 2 - 66 * a[10]) / 4))

    # Also check D^[2] P(s2) / C(12,2) mod 2!
    s2 = sp.Symbol('s2')
    D2 = sum(comb(10, j) * a[j] * s2**(10 - j) for j in range(11)).subs(subs)
    D2_poly = sp.Poly(D2, s2, *a[1:12])
    D2_mod2 = sum(sp.Integer(int(c) % 2) * sp.prod(v**e for v, e in zip((s2,) + tuple(a[1:12]), m))
                  for m, c in D2_poly.terms() if int(c) % 2 != 0)
    print("D^[2]P(s2)/66 mod 2 =", D2_mod2)

    # Also check D^[10] P(s10) / C(12,10) mod 2!
    s10 = sp.Symbol('s10')
    D10 = sum(comb(2, j) * a[j] * s10**(2 - j) for j in range(3)).subs(subs)
    D10_poly = sp.Poly(D10, s10, *a[1:12])
    D10_mod2 = sum(sp.Integer(int(c) % 2) * sp.prod(v**e for v, e in zip((s10,) + tuple(a[1:12]), m))
                   for m, c in D10_poly.terms() if int(c) % 2 != 0)
    print("D^[10]P(s10)/66 mod 2 =", D10_mod2)


def verify_2adic_higher():
    """Check if D^[k]P(1) or P(1) mod 8, 16, ... gives even MORE forced cluster memberships!"""
    print("\n=== Checking ALL 2-adic cluster assignments compatible with s4=0, s8=1, s2=1, s10=0 ===")
    # Also remember s_k in {0, 1} mod p_2 for ALL k in 1..11 (since P(x) = x^8(x-1)^4 mod p_2)!
    # Check using exact divided Hasse recurrence modulo 2^m!
    # First check modulo 2: a_i mod 2 for each pattern t_1..t_11 in {0,1}
    # with t_2=0 (s10), t_4=1 (s8), t_8=0 (s4), t_10=1 (s2)
    def run_mod(p, mod_pow, fixed, check_P1=True):
        M = p ** mod_pow
        free_idx = [i for i in range(1, 12) if i not in fixed]
        survivors = []
        for vals in product(range(p), repeat=len(free_idx)):
            t = dict(fixed)
            for idx, v in zip(free_idx, vals):
                t[idx] = v
            # Check exact congruence modulo p only (for t_i in {0,1} mod p, we can't assume t_i is exact int mod M unless testing 2-root patterns!)
            # So here we test EXACT t_i in {0,1} first to see what mod p^m kills!
            a = [1]
            for i in range(1, 12):
                ti = t[i]
                val = (-sum(comb(i, j) * a[j] * (ti ** (i - j)) for j in range(i))) % M
                a.append(val)
            a.append(0)
            if check_P1:
                p1 = sum(comb(12, j) * a[j] for j in range(13)) % M
                if p1 == 0:
                    survivors.append((t, a))
            else:
                survivors.append((t, a))
        return survivors

    # Test 2-adic mod 2, 4, 8, 16 for EXACT binary t_i in {0,1} with t4=1, t8=0
    print("\nFor EXACT binary t_i in {0,1} (2-root witness patterns, s4=0, s8=1):")
    for k in [1, 2, 3, 4, 5, 6]:
        surv = run_mod(2, k, {4: 1, 8: 0})
        print(f"  mod 2^{k:d}: {len(surv)} / 512 survivors")
        if len(surv) <= 16:
            for t, a in surv:
                pat = ''.join(str(t[12 - kk]) for kk in range(1, 12))
                print(f"    pat(k=1..11)={pat}")

    # Now test 3-adic: s3=0 (t9=0), s9=1 (t3=1)
    print("\nFor EXACT binary t_i in {0,1} (2-root witness patterns, s3=0, s9=1):")
    for k in [1, 2, 3, 4]:
        surv = run_mod(3, k, {3: 1, 9: 0})
        print(f"  mod 3^{k:d}: {len(surv)} / 512 survivors")
        if len(surv) <= 16:
            for t, a in surv:
                pat = ''.join(str(t[12 - kk]) for kk in range(1, 12))
                print(f"    pat(k=1..11)={pat}")

    # Also test s3=1 (t9=1), s9=0 (t3=0)
    print("\nFor EXACT binary t_i in {0,1} (2-root witness patterns, s3=1, s9=0):")
    for k in [1, 2, 3, 4]:
        surv = run_mod(3, k, {3: 0, 9: 1})
        print(f"  mod 3^{k:d}: {len(surv)} / 512 survivors")
        if len(surv) <= 16:
            for t, a in surv:
                pat = ''.join(str(t[12 - kk]) for kk in range(1, 12))
                print(f"    pat(k=1..11)={pat}")


def verify_general_3adic():
    """Symbolically examine 3-adic (9,3) cluster s3=0, s9=1."""
    print("\n=== Symbolic 3-adic analysis (s3=0, s9=1) ===")
    a = [sp.Integer(1)] + list(sp.symbols('a1:13'))
    subs = {a[9]: 0, a[12]: 0}
    eq_s9 = sum(comb(3, j) * a[j] for j in range(4))
    a3_expr = sp.solve(eq_s9, a[3])[0]
    subs[a[3]] = a3_expr
    print("a3 =", a3_expr)
    P1 = sp.expand(sum(comb(12, j) * a[j] for j in range(13)).subs(subs))
    P1_poly = sp.Poly(P1, *a[1:12])
    terms_mod9 = [( [f'a{i+1}^{e}' for i, e in enumerate(m) if e], int(c) % 9 )
                  for m, c in P1_poly.terms() if int(c) % 9 != 0]
    print("P(1) mod 9 terms:", terms_mod9)
    # Check v_3 of P(1) - ...
    for j in range(13):
        print(f"  j={j:2d}: C(12,j)={comb(12,j):4d}, mod 9 = {comb(12,j)%9}, mod 27 = {comb(12,j)%27}")
    # Also check D^[3]P(s3)/C(12,3) and D^[9]P(s9)/C(12,9) and D^[6]P(s6)/C(12,6) mod 3!
    s = sp.Symbol('s')
    for k in [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]:
        i = 12 - k
        Dk = sum(comb(i, j) * a[j] * s**(i - j) for j in range(i + 1)).subs(subs)
        Dk_poly = sp.Poly(Dk, s, *a[1:12])
        Dk_mod3 = sum(sp.Integer(int(c) % 3) * sp.prod(v**e for v, e in zip((s,) + tuple(a[1:12]), m))
                      for m, c in Dk_poly.terms() if int(c) % 3 != 0)
        print(f"  k={k:2d} (i={i:2d}): D^[k]P(s)/C(12,k) mod 3 = {Dk_mod3}")


if __name__ == '__main__':
    verify_2adic_s2_s10()
    verify_2adic_higher()
    verify_general_3adic()
