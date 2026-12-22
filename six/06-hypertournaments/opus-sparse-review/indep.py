#!/usr/bin/env python3
"""Independent re-verification of the sparse-Ramsey obstruction (review copy).

Written from the statements in proof.md only; shares no code with obstruction/.
Generic in the arity n and the constraint size t (sides have t vertices).

Side enumeration is a *sound overestimate*: every family of block traces E_j
(|E_j| between the minimum that can carry a deviating tuple and m=t-2) that
satisfies condition (2) on EVERY subset W' of the side's base, with every tag
and every order-preserving placement of E_j inside its block.  This is exactly
what Lemma 1 guarantees (L >= t), nothing more.
"""
import itertools as it
from functools import lru_cache
from collections import Counter
from math import comb
import sys, json


def parity(seq):
    s = 0
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            s ^= seq[i] > seq[j]
    return s


class Space:
    """n-hypertournaments on vertex set range(k); code bit j = omega of j-th
    increasing n-tuple in lexicographic order."""

    def __init__(self, n, k):
        self.n, self.k = n, k
        self.tups = list(it.combinations(range(k), n))
        self.idx = {T: i for i, T in enumerate(self.tups)}
        # pull-back tables: new structure omega'(T) = omega(p(T))
        self.perms = list(it.permutations(range(k)))
        self.tab = []
        for p in self.perms:
            row = []
            for T in self.tups:
                img = [p[i] for i in T]
                row.append((self.idx[tuple(sorted(img))], parity(img)))
            self.tab.append(row)
        self._cls = {}
        self.reps = []

    def omega(self, code, seq):
        return ((code >> self.idx[tuple(sorted(seq))]) & 1) ^ parity(seq)

    def pull(self, code, row):
        out = 0
        for j, (s, pa) in enumerate(row):
            if ((code >> s) & 1) ^ pa:
                out |= 1 << j
        return out

    def orbit(self, code):
        return {self.pull(code, row) for row in self.tab}

    def cls(self, code):
        """class index = rank of orbit minimum among orbit minima seen in
        increasing order; call build() first for a global numbering."""
        return self._cls[code]

    def build(self):
        N = 1 << len(self.tups)
        for c in range(N):
            if c in self._cls:
                continue
            orb = self.orbit(c)
            assert min(orb) == c
            for z in orb:
                self._cls[z] = len(self.reps)
            self.reps.append(c)
        return self

    def burnside(self):
        """Number of classes by Burnside with the sign twist (independent of build)."""
        tot = 0
        for row in self.tab:
            seen = set(); fixed = 1
            for j0 in range(len(self.tups)):
                if j0 in seen:
                    continue
                j, acc = j0, 0
                while True:
                    seen.add(j)
                    s, pa = row[j]
                    acc ^= pa
                    j = s
                    if j == j0:
                        break
                fixed *= 2 if acc == 0 else 0
                if not fixed:
                    break
            tot += fixed
        assert tot % len(self.tab) == 0
        return tot // len(self.tab)

    def links(self, code, u, v, order):
        r = self.n - 2
        return [self.omega(code, (u, v) + J) for J in it.combinations(order, r)]

    def pair_cancelling(self, code):
        k = self.k
        for u, v in it.combinations(range(k), 2):
            rest = [x for x in range(k) if x not in (u, v)]
            for order in it.permutations(rest):
                if len(set(self.links(code, u, v, order))) == 1:
                    return False
        return True

    def templates(self, code):
        """All (c, pattern): ordered special pair (u,v), order of the rest with
        constant link c.  pattern=(base bits, a bits, b bits) indexed by
        position subsets of range(m) in lex order."""
        n, k = self.n, self.k
        m = k - 2
        out = set()
        for u, v in it.permutations(range(k), 2):
            rest = [x for x in range(k) if x not in (u, v)]
            for order in it.permutations(rest):
                L = set(self.links(code, u, v, order))
                if len(L) != 1:
                    continue
                c = L.pop()
                base = tuple(self.omega(code, [order[i] for i in S]) for S in it.combinations(range(m), n))
                A = tuple(self.omega(code, [u] + [order[i] for i in S]) for S in it.combinations(range(m), n - 1))
                B = tuple(self.omega(code, [v] + [order[i] for i in S]) for S in it.combinations(range(m), n - 1))
                out.add((c, (base, A, B)))
        return out

    def force(self, c, pat):
        """structure on a=0,b=1, block 2..k-1 with link of (a,b) constant c."""
        n, k = self.n, self.k
        m = k - 2
        base, A, B = pat
        val = {}
        for S, z in zip(it.combinations(range(m), n), base):
            val[tuple(2 + i for i in S)] = z
        for S, z in zip(it.combinations(range(m), n - 1), A):
            val[(0,) + tuple(2 + i for i in S)] = z
        for S, z in zip(it.combinations(range(m), n - 1), B):
            val[(1,) + tuple(2 + i for i in S)] = z
        for S in it.combinations(range(m), n - 2):
            val[(0, 1) + tuple(2 + i for i in S)] = c
        assert len(val) == len(self.tups)
        return sum(val[T] << j for j, T in enumerate(self.tups))


# ---------- side enumeration ----------

def ok2(traces, Wset, r):
    """condition (2) on every subset W' of Wset with |W'| >= r"""
    W = sorted(Wset)
    for s in range(r + 1, len(W) + 1):
        for Wp in it.combinations(W, s):
            Wp = set(Wp)
            lhs = sum(max(len(E & Wp) - r, 0) for E in traces)
            if lhs > s - r:
                return False
    return True


@lru_cache(maxsize=None)
def shapes(n, t, onepoint):
    """All trace families (tuples of frozensets) satisfying (2) on all subsets.
    Base-only side: W=range(t), only traces of size >= n matter.
    One-point side: W=range(1,t), traces of size >= n-1 matter."""
    r, m = n - 2, t - 2
    W = list(range(1, t)) if onepoint else list(range(t))
    lo = n - 1 if onepoint else n
    cands = [frozenset(E) for s in range(lo, m + 1) for E in it.combinations(W, s)]
    out = []

    def rec(i, cur):
        out.append(tuple(cur))
        for j in range(i, len(cands)):
            nxt = cur + [cands[j]]
            if ok2(nxt, set(W), r):
                rec(j + 1, nxt)
    rec(0, [])
    return out


def trace_options(n, t, E, onepoint, P0, P1, x):
    """distinct value-assignments one trace E can impose (dict tuple->bit)."""
    m = t - 2
    Es = sorted(E)
    res = set()
    for P in (P0, P1):
        base, A, B = P
        X = A if x == 0 else B
        bidx = {S: i for i, S in enumerate(it.combinations(range(m), n))}
        oidx = {S: i for i, S in enumerate(it.combinations(range(m), n - 1))}
        for pos in it.combinations(range(m), len(Es)):
            phi = dict(zip(Es, pos))
            asg = []
            for T in it.combinations(Es, n):
                asg.append((T, base[bidx[tuple(phi[v] for v in T)]]))
            if onepoint:
                for T in it.combinations(Es, n - 1):
                    asg.append(((0,) + T, X[oidx[tuple(phi[v] for v in T)]]))
            res.add(tuple(asg))
    return sorted(res)


def side_classes(sp, g, beta, P0, P1, onepoint, x):
    n, t = sp.n, sp.k
    default = {}
    for T in sp.tups:
        default[T] = beta if (onepoint and T[0] == 0) else g
    out = set()
    for sh in shapes(n, t, onepoint):
        opts = [trace_options(n, t, E, onepoint, P0, P1, x) for E in sh]
        for choice in it.product(*opts):
            val = dict(default)
            for asg in choice:
                for T, z in asg:
                    val[T] = z
            out.add(sp.cls(sum(val[T] << j for j, T in enumerate(sp.tups))))
    return out


_cache = {}


def all_sides(sp, g, a, b, P0, P1):
    key = (g, a, b, P0, P1)
    if key in _cache:
        return _cache[key]
    S = set()
    k0 = ('base', g, P0[0], P1[0])
    if k0 not in _cache:
        _cache[k0] = side_classes(sp, g, None, P0, P1, False, None)
    S |= _cache[k0]
    for x, beta in ((0, a), (1, b)):
        kx = ('one', g, beta, P0[0], P0[1 + x], P1[0], P1[1 + x])
        if kx not in _cache:
            _cache[kx] = side_classes(sp, g, beta, P0, P1, True, x)
        S |= _cache[kx]
    _cache[key] = S
    return S


def distinguishes(a, b, P0, P1):
    return a != b or P0[1] != P0[2] or P1[1] != P1[2]
