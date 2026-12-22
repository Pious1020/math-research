"""Exact verification + classification of enum.c output.
Checks every reported clique with Fractions, classifies, and cross-checks
small H with an independent pure-Python Bron-Kerbosch (all maximal cliques)."""
from fractions import Fraction as F
from math import gcd, lcm
import json, sys, re
from itertools import combinations

def ht(x): return max(x.numerator, x.denominator)

def load(paths):
    cl, meta = {}, {}
    for p in paths:
        for line in open(p):
            if line.startswith('#'):
                d = dict(kv.split('=') for kv in line[2:].split())
                meta[int(d['H'])] = d; continue
            t = line.split(); H, k = int(t[0]), int(t[1])
            cl.setdefault(H, []).append([F(1)] + [F(s) for s in t[2:]])
    return cl, meta

def classify(S, H):
    S = sorted(S)
    if S == [F(i) for i in range(1, H+1)]: return 'identity {1..H}'
    if S == sorted(F(H, i) for i in range(1, H+1)): return 'reciprocal {H/i} = L/{1..H}'
    return 'EXCEPTIONAL'

def bk_maxcliques(H):
    V = [F(p, q) for p in range(2, H+1) for q in range(1, p) if gcd(p, q) == 1]
    N = {v: {w for w in V if w != v and ht(v/w) <= H} for v in V}
    best = [0, []]
    def rec(R, P, X):
        if not P and not X:
            if len(R) > best[0]: best[0], best[1] = len(R), [R]
            elif len(R) == best[0]: best[1].append(R)
            return
        u = max(P | X, key=lambda w: len(N[w] & P))
        for v in list(P - N[u]):
            rec(R + [v], P & N[v], X & N[v]); P = P - {v}; X = X | {v}
    rec([], set(V), set())
    return best[0], sorted(sorted([F(1)] + c) for c in best[1])

cl, meta = load(sys.argv[1:])
out = {'Hrange': [min(meta), max(meta)], 'per_H': {}, 'exceptional': []}
for H in sorted(meta):
    sets = cl.get(H, [])
    assert int(meta[H]['maxcliques']) == len(sets)
    for S in sets:
        assert len(S) == H and len(set(S)) == H
        assert all(ht(a/b) <= H for a, b in combinations(S, 2)), (H, S)
        # no extension possible: covered by enumeration count (an (H+1)-clique would give H+1 >= 3 sub-cliques)
    cls = [classify(S, H) for S in sets]
    # integer representative: d * S, d = lcm of denominators
    reps = [sorted(int(x * lcm(*(y.denominator for y in S))) for x in S) for S in sets]
    out['per_H'][H] = {'count': len(sets), 'classes': cls, 'integer_sets': reps,
                       'V': int(meta[H]['V']), 'E': int(meta[H]['E']),
                       'rootcolors': int(meta[H]['rootcolors']), 'nodes': int(meta[H]['nodes'])}
    for c, r in zip(cls, reps):
        if c == 'EXCEPTIONAL': out['exceptional'].append({'H': H, 'set': r})
    assert len(sets) >= 1 and len(sets) < H + 1 or H <= 2  # sanity: implies omega = H exactly
# independent cross-check
xc = {}
for H in range(2, 15):
    w, cs = bk_maxcliques(H)
    mine = sorted(sorted(S) for S in cl.get(H, []))
    xc[H] = (w + 1 == H) and (cs == mine)
    assert xc[H], H
out['bk_crosscheck_H2_14'] = all(xc.values())
json.dump(out, open('classification.json', 'w'), indent=1, default=str)
print('H range', out['Hrange'], 'exceptional:', out['exceptional'])
print('counts:', {k: v for k, v in __import__('collections').Counter(d['count'] for d in out['per_H'].values()).items()})
print('BK cross-check H=2..14 OK:', out['bk_crosscheck_H2_14'])
