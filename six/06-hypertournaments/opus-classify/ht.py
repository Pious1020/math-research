"""Core utilities for n-hypertournaments (search side).

Encoding: a structure on vertices 0..N-1 is an int `code`; bit j is
omega of the j-th increasing n-tuple in itertools.combinations order.
omega of any injective tuple = bit of its sorted version + parity of sort.
"""
import itertools as it
from functools import lru_cache


@lru_cache(None)
def tuples(N, n):
    return tuple(it.combinations(range(N), n))


@lru_cache(None)
def tindex(N, n):
    return {T: j for j, T in enumerate(tuples(N, n))}


def parity(seq):
    s = list(seq)
    p = 0
    for i in range(len(s)):
        for j in range(i + 1, len(s)):
            if s[i] > s[j]:
                p ^= 1
    return p


def omega(code, N, n, tup):
    s = tuple(sorted(tup))
    return ((code >> tindex(N, n)[s]) & 1) ^ parity(tup)


@lru_cache(None)
def perm_table(N, n):
    """For each permutation p (new vertex i is old vertex p[i]) return list of
    (old index, flip) for each new sorted tuple."""
    idx = tindex(N, n)
    out = []
    for p in it.permutations(range(N)):
        row = []
        for T in tuples(N, n):
            img = tuple(p[x] for x in T)
            row.append((idx[tuple(sorted(img))], parity(img)))
        out.append(tuple(row))
    return tuple(out)


def apply(code, row):
    c = 0
    for j, (o, f) in enumerate(row):
        c |= (((code >> o) & 1) ^ f) << j
    return c


def orbit(code, N, n):
    return {apply(code, row) for row in perm_table(N, n)}


def canon(code, N, n):
    return min(orbit(code, N, n))


def induced(code, N, n, S):
    """Restriction to sorted vertex list S, relabelled 0..len(S)-1."""
    idx = tindex(N, n)
    c = 0
    for j, T in enumerate(tuples(len(S), n)):
        c |= ((code >> idx[tuple(S[x] for x in T)]) & 1) << j
    return c


def is_pc(code, N, n):
    """Pair-cancelling (Def 3.1): N >= n+1 and for every ordered pair u,v and every
    linear order on the rest, link values on increasing (n-2)-tuples not constant."""
    if N < n + 1:
        return False
    for u, v in it.permutations(range(N), 2):
        rest = [x for x in range(N) if x not in (u, v)]
        for order in it.permutations(rest):
            vals = {omega(code, N, n, (u, v) + T) for T in it.combinations(order, n - 2)}
            if len(vals) == 1:
                return False
    return True


def constant_code(N, n, val=0):
    return ((1 << len(tuples(N, n))) - 1) if val else 0


def all_types(N, n):
    """Return sorted list of canonical representatives (orbit minima)."""
    m = len(tuples(N, n))
    seen = bytearray(1 << m)
    reps = []
    rows = perm_table(N, n)
    for c in range(1 << m):
        if seen[c]:
            continue
        reps.append(c)
        for row in rows:
            seen[apply(c, row)] = 1
    return reps
