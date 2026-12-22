"""Independent check of Theorem 1 (packing structure) over the FULL length range
(k-1)m < h < km, and of sharpness at h = (k-1)m.

Method differs from one-residue/packings.py: the packing number is computed by a
memoised recursion over count vectors that only removes MINIMAL zero-sum
multisets (atoms), which is enough because any packing of zero-sums refines to a
packing of atoms.  Uniqueness of g and the count phi(m)*C(km-1,h) are checked.
"""
import sys
from functools import lru_cache
from itertools import combinations_with_replacement
from math import gcd, comb, factorial
if not __debug__:
    raise SystemExit('run without -O')


def atoms(m):
    """All minimal zero-sum multisets over C_m as count vectors (tuples)."""
    out = []

    def rec(start, counts, sums):
        # sums: set of nonempty subset sums of current multiset (as residues)
        for x in range(start, m):
            new = {x % m} | {(s + x) % m for s in sums}
            c = list(counts); c[x] += 1
            if (x % m) == 0 or any((s + x) % m == 0 for s in sums):
                # adding x creates a zero-sum; it is an atom iff no proper
                # zero-sum existed before (guaranteed) and the zero-sum uses x
                # and every earlier element: check minimality directly below
                if is_minimal(c, m):
                    out.append(tuple(c))
                continue
            rec(x, tuple(c), sums | new)

    rec(0, tuple([0] * m), set())
    return out


def is_minimal(c, m):
    items = [x for x in range(m) for _ in range(c[x])]
    if sum(items) % m:
        return False
    n = len(items)
    # proper nonempty subsets must not sum to 0
    reach = {}
    sums = set()
    for i, x in enumerate(items):
        pass
    # small n (<= m): brute force over subsets
    for mask in range(1, (1 << n) - 1):
        if sum(items[i] for i in range(n) if mask >> i & 1) % m == 0:
            return False
    return True


def make_pack(m):
    A = atoms(m)

    @lru_cache(None)
    def P(c):
        # first present residue x
        try:
            x = next(i for i in range(m) if c[i])
        except StopIteration:
            return 0
        best = P(tuple(c[i] - (i == x) for i in range(m)))
        for a in A:
            if a[x] and all(a[i] <= c[i] for i in range(m)):
                v = 1 + P(tuple(c[i] - a[i] for i in range(m)))
                if v > best:
                    best = v
        return best
    return P


def normal_units(m, c, k):
    U = [u for u in range(1, m) if gcd(u, m) == 1] if m > 1 else []
    res = []
    for u in U:
        coeffs = [(u * x) % m for x in range(m) for _ in range(c[x])]
        if 0 in coeffs:
            continue
        if sum(coeffs) < k * m:
            res.append(u)
    return res


def multinom(c):
    n = sum(c)
    q = factorial(n)
    for t in c:
        q //= factorial(t)
    return q


def check(m, k):
    P = make_pack(m)
    phi = sum(1 for u in range(1, m) if gcd(u, m) == 1)
    for h in range((k - 1) * m + 1, k * m + 1):
        total = 0
        for ms in combinations_with_replacement(range(m), h):
            c = tuple(ms.count(i) for i in range(m))
            good = P(c) < k
            us = normal_units(m, c, k)
            assert len(us) <= 1, ('nonunique', m, k, ms, us)
            assert good == (len(us) == 1), ('char', m, k, ms, P(c), us)
            if good:
                total += multinom(c)
        assert total == phi * comb(k * m - 1, h), (m, k, h, total)
    # sharpness at h=(k-1)m : zero-free sequences w/o k disjoint zero-sums
    h = (k - 1) * m
    bad_zf = 0
    ex = None
    for ms in combinations_with_replacement(range(1, m), h):
        c = tuple(ms.count(i) for i in range(m))
        if P(c) < k and not normal_units(m, c, k):
            bad_zf += 1
            if ex is None:
                ex = ms
    return bad_zf, ex


if __name__ == '__main__':
    plan = [(2, list(range(2, 9))), (3, list(range(2, 7))), (4, list(range(2, 6))),
            (5, list(range(2, 5))), (6, [2, 3])]
    for k, ms in plan:
        for m in ms:
            bad, ex = check(m, k)
            print(f'PASS k={k} m={m} all h in ({(k-1)*m},{k*m}]; '
                  f'zero-free non-normal at h=(k-1)m: {bad}'
                  + (f' e.g. {ex}' if ex else ''), flush=True)
