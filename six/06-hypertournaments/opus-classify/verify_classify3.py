#!/usr/bin/env python3
"""Independent check of results/classify3.json (shares no code with ht/search/classify3).

1. Enumerates 4- and 5-vertex 3-hypertournaments up to isomorphism by its own
   canonical form (min over permutations of the omega-table on ordered triples
   computed with a cycle-count sign); checks the counts (3 and 12) against a
   Burnside count.
2. Identifies H4, O4, C4 by the d-invariant of Konecny Sec 2.1.1 and P (012,023,034).
3. For every diagram recomputes: side 4/5-types (both one-point extensions),
   a-list != b-list, and for every link the set of 4/5-types through a,b.
4. For every normalized S (L5 in S), decides whether some diagram refutes K_S,
   and prints the unrefuted S, expected to be exactly the 5 AP classes.
"""
import itertools as it, json, sys
from functools import lru_cache


def sgn(tup):
    s = sorted(tup)
    pos = {v: i for i, v in enumerate(s)}
    p = [pos[v] for v in tup]
    seen, cyc = set(), 0
    for i in range(len(p)):
        if i not in seen:
            cyc += 1
            j = i
            while j not in seen:
                seen.add(j)
                j = p[j]
    return (len(p) - cyc) & 1


def om(bits, tup):
    return bits[tuple(sorted(tup))] ^ sgn(tup)


@lru_cache(None)
def canon(m, key):
    """key: tuple of bits on combinations(range(m),3). canonical = min relabelled key"""
    bits = dict(zip(it.combinations(range(m), 3), key))
    best = None
    for p in it.permutations(range(m)):
        # new vertex i := old p[i]
        k2 = tuple(om(bits, (p[x], p[y], p[z])) for x, y, z in it.combinations(range(m), 3))
        if best is None or k2 < best:
            best = k2
    return best


def burnside(m):
    import math
    trip = list(it.combinations(range(m), 3))
    tot = 0
    for g in it.permutations(range(m)):
        # orbits of g on triples; consistent iff accumulated sign around cycle is 0
        seen, cyc, ok = set(), 0, True
        for T in trip:
            if T in seen:
                continue
            cyc += 1
            cur, acc = T, 0
            while True:
                seen.add(cur)
                img = tuple(g[x] for x in cur)
                acc ^= sgn(img)
                cur = tuple(sorted(img))
                if cur == T:
                    break
            if acc:
                ok = False
        tot += (1 << cyc) if ok else 0
    return tot // math.factorial(m)


def dval(key):
    s = [None] * 4
    bits = dict(zip(it.combinations(range(4), 3), key))
    for i in range(4):
        s[i] = bits[tuple(x for x in range(4) if x != i)]
    t = [(s[i] + i) & 1 for i in range(4)]
    return min(t.count(0), t.count(1))


def main(path):
    D = json.load(open(path))
    types5 = sorted({canon(5, key) for key in it.product((0, 1), repeat=10)})
    types4 = sorted({canon(4, key) for key in it.product((0, 1), repeat=4)})
    assert len(types5) == 12 == burnside(5) and len(types4) == 3 == burnside(4)
    dv = {u: dval(u) for u in types4}
    assert sorted(dv.values()) == [0, 1, 2]
    H4 = [u for u in types4 if dv[u] == 0][0]
    O4 = [u for u in types4 if dv[u] == 1][0]
    C4 = [u for u in types4 if dv[u] == 2][0]
    L5 = canon(5, (0,) * 10)
    trip5 = list(it.combinations(range(5), 3))
    P = canon(5, tuple(int(T in {(0, 1, 2), (0, 2, 3), (0, 3, 4)}) for T in trip5))
    sub = {}
    for t in types5:
        bits = dict(zip(trip5, t))
        sub[t] = {canon(4, tuple(bits[T] for T in it.combinations(V, 3))) for V in it.combinations(range(5), 4)}
    assert sub[L5] == {C4}
    others = [t for t in types5 if t != L5]

    def typ(bits, V):
        V = sorted(V)
        key = tuple(bits[T] for T in it.combinations(V, 3))
        return (len(V), canon(len(V), key))

    analysed = []
    for d in D['diagrams']:
        k = d['k']
        A = list(range(k))
        a, b = k, k + 1
        bits = {}
        for j, T in enumerate(it.combinations(A, 3)):
            bits[T] = d['base'] >> j & 1
        assert d['a'] != d['b']
        for j, U in enumerate(it.combinations(A, 2)):
            bits[U + (a,)] = d['a'][j]
            bits[U + (b,)] = d['b'][j]
        side = set()
        for x in (a, b):
            for m in (4, 5):
                for V in it.combinations(A + [x], m):
                    side.add(typ(bits, V))
        links = []
        for lam in it.product((0, 1), repeat=k):
            for x in A:
                bits[(x, a, b)] = lam[x]
            L = set()
            for m in (4, 5):
                for V in it.combinations(A, m - 2):
                    L.add(typ(bits, list(V) + [a, b]))
            links.append(frozenset(L))
        analysed.append((side, set(links)))

    def allowed(S):
        al4 = set().union(*(sub[t] for t in S))
        return {(5, t) for t in S} | {(4, u) for u in al4}

    named = {
        'all': set(types5),
        'Forb(P)': set(types5) - {P},
        'Forb(H4)': {t for t in types5 if H4 not in sub[t]},
        'even=Forb(O4)': {t for t in types5 if O4 not in sub[t]},
        'cyclic=Forb(H4,O4)': {L5},
    }
    unref = []
    total = 0
    for r in range(len(others) + 1):
        for extra in it.combinations(others, r):
            S = {L5, *extra}
            total += 1
            Al = allowed(S)
            if not any(side <= Al and all(not (L <= Al) for L in links) for side, links in analysed):
                unref.append(S)
    print('normalized classes', total, 'diagrams', len(analysed), 'unrefuted', len(unref))
    for S in unref:
        nm = [k for k, v in named.items() if v == S]
        print('  unrefuted:', nm or 'UNNAMED', 'size', len(S))
    ok = sorted(map(sorted, unref)) == sorted(map(sorted, named.values()))
    print('UNREFUTED == the 5 named AP classes:', ok)
    return ok


if __name__ == '__main__':
    sys.exit(0 if main(sys.argv[1] if len(sys.argv) > 1 else 'results/classify3.json') else 1)
