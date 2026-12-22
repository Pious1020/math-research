#!/usr/bin/env python3
"""Brute-force check of the free-bit maximisation in section 3 and of the final
exponent in (1)."""
from math import comb
bad = 0
for n in range(3, 8):
    r = n - 2
    for t in range(n + 1, n + 25):
        m, b = t - 2, t - n
        def best(B, f):          # unbounded knapsack over z in [1,b], sum z <= B
            v = [0] * (B + 1)
            for s in range(1, B + 1):
                v[s] = max([v[s - 1]] + [v[s - z] + f(z) for z in range(1, min(b, s) + 1)])
            return v[B]
        one = best(t - 1 - r, lambda z: comb(z + r + 1, n))   # base + one-point bits
        base = best(t - r, lambda z: comb(z + r, n))          # base-only side
        claim_one = comb(t - 1, n) + 1
        claim_base = comb(t - 2, n) + 1 if b >= 2 else 0
        if one != claim_one or base != claim_base or max(one, base) > claim_one:
            bad += 1; print('MISMATCH', n, t, one, claim_one, base, claim_base)
        # exponent: C(t-1,n)+1 - (C(t,n)-C(t-2,n-2)) == -C(t-2,n-1)+1
        assert claim_one - (comb(t, n) - comb(t - 2, n - 2)) == -comb(t - 2, n - 1) + 1
print('section-3 maximisation: mismatches', bad)
