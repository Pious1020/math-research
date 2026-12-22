#!/usr/bin/env python3
"""Reproduce: unbounded 3-hypertournament classes defined by forbidden
structures on <= 5 vertices; which have AP?

A normalized class K_S is given by a set S of allowed 5-vertex types with
L5 (the constant/linear type) in S; allowed 4-types = those inside some member
of S.  For each S we look for a one-point non-amalgamation diagram (search.py).
A diagram D refutes every S' with Side(D) <= S' and, for every link, some
amalgam 5-type (or 4-type) outside S'.  CEGAR over S: SAT on 11 bits.
Output: results/classify3.json with diagrams and the list of unrefuted S.
"""
import itertools as it, json, sys, time
from pysat.solvers import Cadical153
import ht, search

n = 3
T5 = json.load(open('types.json'))['3_5']
T4 = json.load(open('types.json'))['3_4']
LIN5 = ht.canon(0, 5, 3)
c5 = {}
for c in range(1 << 10):
    c5[c] = ht.canon(c, 5, 3)
c4 = {c: ht.canon(c, 4, 3) for c in range(16)}
sub4 = {t: {c4[ht.induced(t, 5, 3, S)] for S in it.combinations(range(5), 4)} for t in T5}
others = [t for t in T5 if t != LIN5]
X = {t: i + 1 for i, t in enumerate(others)}   # SAT var: t allowed


def family_of(S):
    allowed4 = set().union(*(sub4[t] for t in S))
    return [(5, t) for t in T5 if t not in S] + [(4, t) for t in T4 if t not in allowed4]


def types_in(code, N, sets):
    """types of subsets of size 4/5 (sets: list of sorted vertex tuples)"""
    out = set()
    for V in sets:
        c = ht.induced(code, N, 3, V)
        out.add((len(V), (c5 if len(V) == 5 else c4)[c]))
    return out


def analyse(D):
    """Side types and, for each link, the amalgam types through a,b."""
    k = D['k']
    N = k + 2
    idx = ht.tindex(N, 3)
    full = 0
    for j, T in enumerate(it.combinations(range(k), 3)):
        if D['base'] >> j & 1:
            full |= 1 << idx[T]
    for j, U in enumerate(it.combinations(range(k), 2)):
        if D['a'][j]:
            full |= 1 << idx[U + (k,)]
        if D['b'][j]:
            full |= 1 << idx[U + (k + 1,)]
    small = lambda V: [S for m in (4, 5) for S in it.combinations(V, m)]
    side = types_in(full, N, small(list(range(k + 1)))) | types_in(full, N, small(list(range(k)) + [k + 1]))
    through = [S for S in small(list(range(N))) if k in S and k + 1 in S]
    links = []
    for lam in range(1 << k):
        code = full
        for x in range(k):
            if lam >> x & 1:
                code |= 1 << idx[(x, k, k + 1)]
        links.append(types_in(code, N, through))
    return side, links


def refuted_clause_parts(side, links):
    """D refutes S iff side<=S(+allowed4) and every link has a type outside."""
    return side, links


def ok_types(S):
    allowed4 = set().union(*(sub4[t] for t in S))
    return {(5, t) for t in S} | {(4, t) for t in allowed4}


def refutes(side, links, S):
    A = ok_types(S)
    return side <= A and all(not (L <= A) for L in links)


def main(kmax=7, tl=120):
    sol = Cadical153()
    diagrams = []
    survivors = []
    nv = len(others)
    # encode "type (m,t) allowed" as literal over S-vars
    # 5-type t: X[t] (LIN5 always true); 4-type u: OR of X[t] for t containing u
    aux = {}
    def allowed_lit(typ):
        nonlocal nv
        m, t = typ
        if m == 5:
            return None if t == LIN5 else X[t]
        if typ in aux:
            return aux[typ]
        cont = [s for s in T5 if t in sub4[s]]
        if LIN5 in cont:
            aux[typ] = None
            return None
        nv += 1
        v = nv
        sol.add_clause([-v] + [X[s] for s in cont])
        for s in cont:
            sol.add_clause([v, -X[s]])
        aux[typ] = v
        return v
    t0 = time.time()
    while sol.solve():
        m = sol.get_model()
        S = [LIN5] + [t for t in others if X[t] <= len(m) and m[X[t] - 1] > 0]
        fam = family_of(S)
        found = None
        for twin in (1, None):
            k, x = search.find(n, fam, 3, kmax, tl, twin=twin)
            if k is not None:
                found = x
                break
        if found is None:
            survivors.append(dict(S=S, reason=x))
            print('SURVIVOR', S, x, flush=True)
            sol.add_clause([(-X[t] if t in S else X[t]) for t in others])
            continue
        side, links = analyse(found)
        assert refutes(side, links, S)
        diagrams.append(dict(k=found['k'], base=found['base'], a=found['a'], b=found['b']))
        # learned: NOT(side<=S and all links not<=S)  ==  OR(side type disallowed) OR OR_link(link <= S)
        cl = []
        for typ in side:
            l = allowed_lit(typ)
            if l is not None:
                cl.append(-l)
        uniq = {frozenset(L) for L in links}
        for L in uniq:
            lits = [allowed_lit(typ) for typ in L]
            lits = [l for l in lits if l is not None]
            nv += 1
            e = nv
            for l in lits:
                sol.add_clause([-e, l])
            cl.append(e)
        sol.add_clause(cl)
        print(len(diagrams), 'S=', len(S), 'k=', found['k'], '%.0fs' % (time.time() - t0), flush=True)
    json.dump(dict(types5=T5, lin5=LIN5, diagrams=diagrams, survivors=survivors), open('results/classify3.json', 'w'))
    print('DONE diagrams', len(diagrams), 'survivors', len(survivors))
    for s in survivors:
        print(s)


if __name__ == '__main__':
    main()
