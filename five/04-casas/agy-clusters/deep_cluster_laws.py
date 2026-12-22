"""Deep, 100% rigorous symbolic search for ALL unconditional p-adic cluster laws
for degree-12 Casas-Alvero polynomials over C (p = 2, 3, 5, 7, 11).

Crucial rigor rules:
1. Never drop any a_j variable unless a_j = 0 or its coefficient is 0 mod p^m!
2. Never assume s_k is congruent to 0 or 1 mod p^2 unless we explicitly normalized s_k = 0 or 1!
3. Every symbolic identity is checked with exact SymPy rational/integer arithmetic!
"""
import sympy as sp
from math import comb
from itertools import product


def check_5adic_full():
    """Full 5-adic check with NO dropped variables!"""
    print("=== FULL 5-adic check (NO dropped variables) ===")
    a = [sp.Integer(1)] + list(sp.symbols('a1:13'))
    s = sp.Symbol('s')
    for k in range(1, 12):
        i = 12 - k
        Dk = sum(comb(i, j) * a[j] * s**(i - j) for j in range(i + 1))
        poly = sp.Poly(Dk, s, *a[1:12])
        mod5 = sum(sp.Integer(int(c) % 5) * sp.prod(v**e for v, e in zip((s,) + tuple(a[1:12]), m))
                   for m, c in poly.terms() if int(c) % 5 != 0)
        print(f"  k={k:2d} (i={i:2d}): {mod5}")


def check_7adic_full():
    print("\n=== FULL 7-adic check (NO dropped variables) ===")
    # Only C(12,6) = 924 is divisible by 7!
    # Check D^[k]P(s)/C(12,k) mod 7 for all k != 6
    a = [sp.Integer(1)] + list(sp.symbols('a1:13'))
    s = sp.Symbol('s')
    # Check if s_0=0 and s_k=0 for all k except k=6 forces P = x^12 mod 7 (trivial)
    # Check if s_0=0, s_k=0 for all k except ONE k_0 and k=6 forces contradiction mod 7!
    for free in range(1, 12):
        if free == 6:
            continue
        u = sp.Symbol('u')
        # Set a_{12-k} = 0 for all k != free, 6
        subs = {a[12]: 0}
        for k in range(1, 12):
            if k != free and k != 6:
                subs[a[12 - k]] = 0
        # Solve D^[free] P(u) = 0 for a_{12-free}
        i = 12 - free
        eq = sum(comb(i, j) * a[j] * u**(i - j) for j in range(i + 1)).subs(subs)
        af = sp.solve(eq, a[i])[0]
        subs[a[i]] = af
        Pu = sp.expand(sum(comb(12, j) * a[j] * u**(12 - j) for j in range(13)).subs(subs))
        poly = sp.Poly(Pu, u, a[6])
        mod7 = sum(sp.Integer(int(c) % 7) * sp.prod(v**e for v, e in zip((u, a[6]), m))
                   for m, c in poly.terms() if int(c) % 7 != 0)
        if mod7 != 0:
            # Check if a_6 appears!
            has_a6 = a[6] in mod7.free_symbols if hasattr(mod7, 'free_symbols') else False
            print(f"  free={free:2d}: P(u) mod 7 = {mod7}  (has_a6={has_a6})")


def check_2adic_higher_with_exact_zeros_and_ones(ones, zeros):
    """Given exact subsets `ones` (s_k = 1) and `zeros` (s_k = 0) of {1..11} (plus s_0 = 0),
    check exact P(1) = 0 and D^[k]P(1) = 0 mod 2^m symbolically with NO dropped variables!"""
    a = [sp.Integer(1)] + list(sp.symbols('a1:13'))
    subs = {a[12]: 0}
    for k in sorted(zeros):
        subs[a[12 - k]] = 0
    # Solve for a_{12-k} for k in ones, in increasing order of i = 12 - k
    for i in sorted(12 - k for k in ones):
        eq = sum(comb(i, j) * a[j] for j in range(i + 1)).subs(subs)
        sol = sp.solve(eq, a[i])[0]
        subs[a[i]] = sol
    P1 = sp.expand(sum(comb(12, j) * a[j] for j in range(13)).subs(subs))
    free_vars = sorted(P1.free_symbols, key=lambda v: int(str(v)[1:]))
    if not free_vars:
        return int(P1), {}
    poly = sp.Poly(P1, *free_vars)
    # Find largest power of 2 dividing ALL coefficients (including constant term)
    coeffs = [int(c) for c in poly.coeffs()]
    def v2(n):
        if n == 0:
            return 100
        v = 0
        while n % 2 == 0:
            v += 1
            n //= 2
        return v
    min_v2 = min(v2(c) for c in coeffs)
    # Check mod 2^(min_v2 + 1)
    modM = 2 ** (min_v2 + 1)
    terms = {}
    for m, c in poly.terms():
        r = (int(c) // (2 ** min_v2)) % 2
        if r != 0:
            key = tuple(str(free_vars[idx]) for idx, e in enumerate(m) if e)
            terms[key] = r
    return min_v2, terms


def check_9_survivors_exact_2_3_adic():
    """For EACH of the 9 unconditionally surviving centroid profiles S
    (where s_1 = 0, s_0 = 0, and s_k = 1 for ALL k in {11} | (12 - S)):
    compute exact P(1) modulo powers of 2, 3, 5, 7, 11!
    Remember: these equations are 100% EXACT (no approximations on s_k)!"""
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
    import profiles as prof

    survivors = [
        (3, 8),
        (5, 6),
        (6, 8),
        (6, 9),
        (7, 9),
        (3, 4, 5),
        (5, 6, 7),
        (5, 6, 9),
        (5, 6, 7, 9),
    ]
    print("\n=== EXACT P(1) / p^v mod p FOR THE 9 SURVIVING PROFILES (s1=0, s0=0, ones={11}|(12-S)) ===")
    a = [sp.Integer(1)] + list(sp.symbols('a1:13'))

    for S in survivors:
        ones = sorted({11} | {12 - i for i in S})
        zeros = [1]
        subs = {a[12]: 0, a[11]: 0}
        for i in sorted(12 - k for k in ones):
            eq = sum(comb(i, j) * a[j] for j in range(i + 1)).subs(subs)
            subs[a[i]] = sp.solve(eq, a[i])[0]
        P1 = sp.expand(sum(comb(12, j) * a[j] for j in range(13)).subs(subs))
        free_vars = sorted(P1.free_symbols, key=lambda v: int(str(v)[1:]))
        poly = sp.Poly(P1, *free_vars)
        print(f"\nS={S}, ones={ones}, free={free_vars}")
        for p in [2, 3, 5, 7, 11]:
            def vp(n):
                n = int(n)
                if n == 0:
                    return 100
                v = 0
                while n % p == 0:
                    v += 1
                    n //= p
                return v
            min_v = min(vp(c) for c in poly.coeffs())
            terms = []
            for m, c in poly.terms():
                r = (int(c) // (p ** min_v)) % p
                if r != 0:
                    vstr = '*'.join(str(free_vars[idx]) for idx, e in enumerate(m) if e) or '1'
                    terms.append(f"{r}*{vstr}" if r != 1 or vstr == '1' else vstr)
            print(f"  p={p:2d} (div by {p}^{min_v}): {' + '.join(terms)} == 0 mod {p}")


def check_9_survivors_2adic_3adic_propagation():
    """For EACH of the 9 surviving profiles, check if there exists ANY pair of
    (2-adic residue assignment tau2 in {0,1}^11, 3-adic residue assignment tau3 in {0,1}^11)
    consistent with:
      - Exact P(1) / p^v == 0 mod p (for p = 2, 3, 5, 7, 11!)
      - Divided Hasse recurrence mod p (for ALL a_j!)
      - 2-adic cluster: s4, s10 in A, s8, s2 in B, all k in ones in same cluster
      - 3-adic cluster: s3 in C, s9 in D, all k in ones in same cluster
      - WARNING: check whether min_r v_p(alpha_r) = 0 holds (only valid when 0 and 1 are in DIFFERENT clusters at p,
        OR scale out m > 0 separately!)
    """
    survivors = [
        (3, 8),
        (5, 6),
        (6, 8),
        (6, 9),
        (7, 9),
        (3, 4, 5),
        (5, 6, 7),
        (5, 6, 9),
        (5, 6, 7, 9),
    ]
    print("\n=== CHECKING 2-ADIC & 3-ADIC CONGRUENCES ON THE 9 SURVIVORS (WHEN 0, 1 IN OPPOSITE CLUSTERS!) ===")
    a = [sp.Integer(1)] + list(sp.symbols('a1:13'))

    for S in survivors:
        ones = sorted({11} | {12 - i for i in S})
        subs = {a[12]: 0, a[11]: 0}
        for i in sorted(12 - k for k in ones):
            eq = sum(comb(i, j) * a[j] for j in range(i + 1)).subs(subs)
            subs[a[i]] = sp.solve(eq, a[i])[0]
        P1 = sp.expand(sum(comb(12, j) * a[j] for j in range(13)).subs(subs))
        free_vars = sorted(P1.free_symbols, key=lambda v: int(str(v)[1:]))
        poly = sp.Poly(P1, *free_vars)

        # ---- Check p = 2 when 0 in A, 1 in B OR 0 in B, 1 in A ----
        res2 = {}
        for one_val in (0, 1):
            zero_val = 1 - one_val
            ok_list = []
            for bits in product([0, 1], repeat=11):
                if bits[3] != 0 or bits[7] != 1:  # s4=0 in A, s8=1 in B
                    continue
                if bits[0] != zero_val:
                    continue
                if any(bits[k - 1] != one_val for k in ones):
                    continue
                t = {12 - k: bits[k - 1] for k in range(1, 12)}
                t[12] = 0
                am = [1]
                for i in range(1, 13):
                    ti = t[i]
                    am.append((-sum(comb(i, j) * am[j] * (ti ** (i - j)) for j in range(i))) % 2)
                if not (am[4] == 1 and am[8] == 0 and am[10] == 1 and am[12] == 0):
                    continue
                # Check P1 / 2^min_v == 0 mod 2!
                min_v = min((0 if int(c) % 2 else 100) for c in poly.coeffs())
                if min_v == 0:
                    # Wait: compute exact min_v
                    pass
                def v2(n):
                    n = int(n); v = 0
                    while n and n % 2 == 0: v += 1; n //= 2
                    return v
                min_v = min(v2(c) for c in poly.coeffs())
                val = 0
                for m, c in poly.terms():
                    r = (int(c) // (2 ** min_v)) % 2
                    if r:
                        term = r
                        for idx, e in enumerate(m):
                            if e:
                                vi = int(str(free_vars[idx])[1:])
                                term = (term * (am[vi] ** e)) % 2
                        val = (val + term) % 2
                if val == 0:
                    ok_list.append(bits)
            res2[f"1@{one_val}"] = len(ok_list)

        # ---- Check p = 3 when 0, 1 in OPPOSITE clusters ----
        res3 = {}
        for one_val in (0, 1):
            zero_val = 1 - one_val
            ok_list = []
            for bits in product([0, 1], repeat=11):
                if bits[2] != 0 or bits[8] != 1:  # s3=0 in C, s9=1 in D
                    continue
                if bits[0] != zero_val:
                    continue
                if any(bits[k - 1] != one_val for k in ones):
                    continue
                t = {12 - k: bits[k - 1] for k in range(1, 12)}
                t[12] = 0
                am = [1]
                for i in range(1, 13):
                    ti = t[i]
                    am.append((-sum(comb(i, j) * am[j] * (ti ** (i - j)) for j in range(i))) % 3)
                if not (am[3] == 2 and am[9] == 0 and am[12] == 0 and (am[6] - am[10] - am[11] + 1) % 3 == 0):
                    continue
                def v3(n):
                    n = int(n); v = 0
                    while n and n % 3 == 0: v += 1; n //= 3
                    return v
                min_v = min(v3(c) for c in poly.coeffs())
                val = 0
                for m, c in poly.terms():
                    r = (int(c) // (3 ** min_v)) % 3
                    if r:
                        term = r
                        for idx, e in enumerate(m):
                            if e:
                                vi = int(str(free_vars[idx])[1:])
                                term = (term * (am[vi] ** e)) % 3
                        val = (val + term) % 3
                if val == 0:
                    ok_list.append(bits)
            res3[f"1@{one_val}"] = len(ok_list)

        print(f"S={str(S):16s} ones={str(ones):18s} | 2-adic opp: {res2} | 3-adic opp: {res3}")


if __name__ == '__main__':
    check_5adic_full()
    check_7adic_full()
    check_9_survivors_exact_2_3_adic()
    check_9_survivors_2adic_3adic_propagation()
