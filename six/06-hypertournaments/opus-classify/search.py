"""CEGAR search for one-point non-amalgamation diagrams in Forb(family).

Diagram over base A={0..k-1}: B1 = A+a, B2 = A+b (new vertex placed last).
Amalgam candidates: C on A+{a,b} (a=k, b=k+1) with free 'link' bits on
n-tuples containing both a and b; or identification a=b, possible iff the
a-bits equal the b-bits.  Failure <=> B1,B2 family-free, a-bits != b-bits,
and every link creates a forbidden copy (necessarily through a and b).

Outer SAT: diagram variables, constrained by a growing set of links.
Inner SAT: given diagram, look for a link with family-free amalgam.
"""
import itertools as it, random, sys, time
from pysat.solvers import Cadical153
import ht


class Problem:
    def __init__(self, n, k, family, twin=None):
        """family: list of (t, code) forbidden types (any sizes >= n)."""
        self.n, self.k = n, k
        self.fam = [(t, sorted(ht.orbit(c, t, n))) for t, c in family]
        self.nv = 0
        # variables
        self.base = {T: self.new() for T in it.combinations(range(k), n)}
        self.av = {U: self.new() for U in it.combinations(range(k), n - 1)}
        self.bv = {U: self.new() for U in it.combinations(range(k), n - 1)}
        self.links = list(it.combinations(range(k), n - 2))
        self.S = Cadical153()
        self.twin = twin
        self.build_outer()

    def new(self):
        self.nv += 1
        return self.nv

    # literal of an increasing n-tuple of vertices of C = A + a(k) + b(k+1)
    def lit(self, T, link=None, model=None):
        k = self.k
        ina, inb = k in T, (k + 1) in T
        if ina and inb:
            return ('c', link[T[:-2]])
        if ina:
            v = self.av[T[:-1]]
        elif inb:
            v = self.bv[T[:-1]]
        else:
            v = self.base[T]
        if model is not None:
            return ('c', 1 if model[v - 1] > 0 else 0)
        return ('v', v)

    def forbid(self, verts, getlit):
        """Clauses forbidding every family member on t-subsets of verts."""
        cls = []
        for t, orb in self.fam:
            for S in it.combinations(verts, t):
                lits = [getlit(T) for T in it.combinations(S, self.n)]
                for c in orb:
                    cl = []
                    ok = False
                    for j, (kind, x) in enumerate(lits):
                        bit = (c >> j) & 1
                        if kind == 'c':
                            if x != bit:
                                ok = True
                                break
                        else:
                            cl.append(-x if bit else x)
                    if ok:
                        continue
                    cls.append(cl)
        return cls

    def build_outer(self):
        k = self.k
        A = list(range(k))
        seen = set()
        for cl in self.forbid(A + [k], self.lit) + self.forbid(A + [k + 1], self.lit):
            key = tuple(sorted(cl))
            if key in seen:
                continue
            seen.add(key)
            if not cl:
                raise ValueError('family member inside every structure')
            self.S.add_clause(cl)
        if self.twin is not None:
            # heuristic restriction: a and b differ exactly on the first `twin` (n-1)-sets
            for j, U in enumerate(self.av):
                x, y = self.av[U], self.bv[U]
                if j < self.twin:
                    self.S.add_clause([x, y]); self.S.add_clause([-x, -y])
                else:
                    self.S.add_clause([-x, y]); self.S.add_clause([x, -y])
        # a-bits != b-bits
        ds = []
        for U in self.av:
            d = self.new()
            x, y = self.av[U], self.bv[U]
            self.S.add_clause([-d, x, y])
            self.S.add_clause([-d, -x, -y])
            ds.append(d)
        self.S.add_clause(ds)

    def add_link(self, link):
        """Require: amalgam with this link contains a family member (through a,b)."""
        k, n = self.k, self.n
        ors = []
        for t, orb in self.fam:
            for S in it.combinations(range(k), t - 2):
                V = list(S) + [k, k + 1]
                lits = [self.lit(T, link) for T in it.combinations(V, n)]
                for c in orb:
                    need = []
                    ok = True
                    for j, (kind, x) in enumerate(lits):
                        bit = (c >> j) & 1
                        if kind == 'c':
                            if x != bit:
                                ok = False
                                break
                        else:
                            need.append(x if bit else -x)
                    if not ok:
                        continue
                    if not need:
                        return  # always satisfied
                    e = self.new()
                    for l in need:
                        self.S.add_clause([-e, l])
                    ors.append(e)
        self.S.add_clause(ors)

    def inner(self, model):
        """Return a link giving a family-free amalgam, or None."""
        k, n = self.k, self.n
        lv = {V: j + 1 for j, V in enumerate(self.links)}
        def getlit(T):
            if k in T and k + 1 in T:
                return ('v', lv[T[:-2]])
            return self.lit(T, model=model)
        cls = []
        # forbid family members on sets containing both a and b
        for t, orb in self.fam:
            for S in it.combinations(range(k), t - 2):
                V = list(S) + [k, k + 1]
                lits = [getlit(T) for T in it.combinations(V, n)]
                for c in orb:
                    cl = []
                    ok = False
                    for j, (kind, x) in enumerate(lits):
                        bit = (c >> j) & 1
                        if kind == 'c':
                            if x != bit:
                                ok = True
                                break
                        else:
                            cl.append(-x if bit else x)
                    if ok:
                        continue
                    cls.append(cl)
        if any(len(c) == 0 for c in cls):
            return None
        s = Cadical153(bootstrap_with=cls)
        if not s.solve():
            s.delete()
            return None
        m = s.get_model()
        s.delete()
        link = {V: (1 if (lv[V] <= len(m) and m[lv[V] - 1] > 0) else 0) for V in self.links}
        return link

    def run(self, tlimit=60, seed=0):
        for v in (0, 1):
            self.add_link({V: v for V in self.links})
        t0 = time.time()
        it_ = 0
        while True:
            if time.time() - t0 > tlimit:
                return 'timeout', it_
            if not self.S.solve():
                return 'unsat', it_
            m = self.S.get_model()
            it_ += 1
            L = self.inner(m)
            if L is None:
                return 'found', self.extract(m)
            self.add_link(L)

    def extract(self, m):
        val = lambda v: 1 if m[v - 1] > 0 else 0
        k, n = self.k, self.n
        base = sum(val(self.base[T]) << j for j, T in enumerate(it.combinations(range(k), n)))
        a = [val(self.av[U]) for U in it.combinations(range(k), n - 1)]
        b = [val(self.bv[U]) for U in it.combinations(range(k), n - 1)]
        return dict(n=n, k=k, base=base, a=a, b=b)


def find(n, family, kmin, kmax, tlimit=60, twin=None):
    for k in range(kmin, kmax + 1):
        P = Problem(n, k, family, twin)
        r, x = P.run(tlimit)
        P.S.delete()
        if r == 'found':
            return k, x
        if r == 'timeout':
            return None, ('timeout', k)
    return None, ('unsat_upto', kmax)
