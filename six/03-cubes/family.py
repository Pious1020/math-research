"""Finite part of the infinite family of counterexamples to Meng's Conjecture 2.

Python 3.10+, standard library only.  No stochastic search or symmetry
reduction.  Generators may repeat.  Run as python3 family.py.
"""
from functools import cache
from math import lcm

SEEDS = (
    (16, 5, (0, 4, 12)),
    (24, 7, (0, 6, 18)),
    (36, 8, (0, 6, 24, 30)),
    (32, 9, (0, 8, 24)),
    (40, 11, (0, 10, 30)),
)

def verify_seed(m, r, B):
    """Search the sorted multisets of generators with bitsets of all prior sums."""
    assert len(set(B)) == len(B) and 0 in B and all(0 <= b < m for b in B)
    mask = (1 << m) - 1
    forbidden = sum(1 << b for b in B)
    @cache
    def extend(q, lo, left):
        if left == 0:
            return ()
        for x in range(lo, m):
            new = ((q << x) & mask) | (q >> (m - x))
            if not new & forbidden:
                suffix = extend(q | new, x, left - 1)
                if suffix is not None:
                    return (x,) + suffix
        return None

    assert extend(1, 0, r) is None, (m, r, B)
    states = extend.cache_info().currsize
    # Sharpness of the first impossible length for this same B.
    shorter = extend(1, 0, r-1)
    assert shorter is not None
    sums = {sum(x for j,x in enumerate(shorter) if (i>>j) & 1) % m
            for i in range(1,1 << (r-1))}
    assert sums.isdisjoint(B)
    print('m',m,'r',r,'B',B,'verified states',states,'length',r-1,'witness',shorter)
    extend.cache_clear()

def construction(d):
    for m, r, B in SEEDS:
        k = d // r
        if len(B) * d < k * m:
            n = lcm(d,k*m)
            assert k > 0 and k*r <= d and n % d == 0 and n % (m*k) == 0
            card = n - len(B) * (n // (k*m))
            assert d * card > (d-1) * n
            return m, r, B, k, n, card
    raise ValueError(d)

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Verification requires enabled assertions')
    for seed in SEEDS:
        verify_seed(*seed)
    # d>=65 follows from 3*(5*k+4) < 16*k for k>=13, k=floor(d/5).
    print('d m r k N |A|')
    for d in [5, *range(7,65)]:
        m, r, B, k, n, card = construction(d)
        print(d,m,r,k,n,card)
    print('PASS all finite cases. For d>=65 use m=16, r=5, k=floor(d/5).')
