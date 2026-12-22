"""Explore the 48 mod-11 centroid profiles from ../profiles.py
and test 2-adic, 3-adic, 5-adic, 7-adic, 11-adic, 13-adic obstructions
for 2-root witness patterns (with multiple root 0 and centroid 1).
"""
import sys
from pathlib import Path
from math import comb
from fractions import Fraction
import collections

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import profiles as prof


def coeffs_from_S_mod(S, p_mod):
    """Given S subset of {2..10} meaning s_{12-i} = 1 for i in S (plus s_{11}=1),
    s_{12-i} = 0 for i not in S (plus s_1=0, s_0=0),
    compute binomial-basis coefficients a_0..a_{12} mod p_mod."""
    a = [1, -1 % p_mod]
    for i in range(2, 11):
        if i in S:
            val = (-sum(comb(i, j) * v for j, v in enumerate(a))) % p_mod
        else:
            val = 0
        a.append(val)
    a.append(0)  # a_11 = 0 (multiple root 0)
    a.append(0)  # a_12 = 0 (root 0)
    return a


def coeffs_from_S_exact(S):
    a = [1, -1]
    for i in range(2, 11):
        if i in S:
            val = -sum(comb(i, j) * v for j, v in enumerate(a))
        else:
            val = 0
        a.append(val)
    a.append(0)
    a.append(0)
    return a


def P_val(a, x):
    return sum(comb(12, j) * a[j] * (x ** (12 - j)) for j in range(13))


def D_val(a, k, x):
    i = 12 - k
    return sum(comb(i, j) * a[j] * (x ** (i - j)) for j in range(i + 1))


def main():
    all_S = list(prof.profiles())
    print(f"Total profiles: {len(all_S)}")

    # Check exact P(1) and factorizations
    print("\n--- Check s4!=s8 and s3!=s9 ---")
    # Recall i = 12 - k, so:
    # k=4 <-> i=8; k=8 <-> i=4
    # k=3 <-> i=9; k=9 <-> i=3
    cnt_48_diff = 0
    cnt_39_diff = 0
    cnt_both = 0
    survivors_48_39 = []
    for S in all_S:
        d48 = (4 in S) != (8 in S)
        d39 = (3 in S) != (9 in S)
        if d48:
            cnt_48_diff += 1
        if d39:
            cnt_39_diff += 1
        if d48 and d39:
            cnt_both += 1
            survivors_48_39.append(S)
    print(f"s4 != s8: {cnt_48_diff}/{len(all_S)}")
    print(f"s3 != s9: {cnt_39_diff}/{len(all_S)}")
    print(f"both:     {cnt_both}/{len(all_S)}")

    # Check P(1) mod various prime powers for ALL 48 profiles!
    print("\n--- Checking exact P(1) divisibility by primes for all 48 ---")
    for S in survivors_48_39:
        a = coeffs_from_S_exact(S)
        p1 = P_val(a, 1)
        assert p1 == prof.conditions(S)
        # Check p-adic valuation of p1 for small primes
        vs = {}
        for p in [2, 3, 5, 7, 11, 13]:
            v = 0
            t = abs(p1)
            while t and t % p == 0:
                v += 1
                t //= p
            vs[p] = v
        # Also check s_k pattern for k=1..11 (i = 12-k)
        pat = ''.join('1' if (12 - k) in S or k == 11 else '0' for k in range(1, 12))
        print(f"S={str(S):28s} pat(k=1..11)={pat} P(1)={p1:12d} v={vs}")

    # Check ALL 2^9 = 512 patterns for s4!=s8, s3!=s9, and mod 2, 3, 5, 7, 11
    print("\n--- Checking ALL 512 patterns (s1=0, s11=1) ---")
    from itertools import combinations
    for modname, fn in [
        ("all", lambda S: True),
        ("s4!=s8", lambda S: (4 in S) != (8 in S)),
        ("s3!=s9", lambda S: (3 in S) != (9 in S)),
        ("both", lambda S: ((4 in S) != (8 in S)) and ((3 in S) != (9 in S))),
        ("P(1)%121==0", lambda S: prof.conditions(S) % 121 == 0),
        ("both & P(1)%121==0", lambda S: ((4 in S) != (8 in S)) and ((3 in S) != (9 in S)) and prof.conditions(S) % 121 == 0),
        ("P(1)%2==0", lambda S: prof.conditions(S) % 2 == 0),
        ("P(1)%4==0", lambda S: prof.conditions(S) % 4 == 0),
        ("P(1)%3==0", lambda S: prof.conditions(S) % 3 == 0),
        ("P(1)%9==0", lambda S: prof.conditions(S) % 9 == 0),
        ("P(1)%5==0", lambda S: prof.conditions(S) % 5 == 0),
        ("P(1)%7==0", lambda S: prof.conditions(S) % 7 == 0),
    ]:
        c = sum(1 for m in range(10) for S in combinations(range(2, 11), m) if fn(S))
        print(f"  {modname:22s}: {c}")


if __name__ == '__main__':
    main()
