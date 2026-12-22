#!/usr/bin/env python3
"""Graded LP lambda(P): min sum_y beta(y), y in Z_P, rows:
   cube rows: for x in Z_P^6: sum_{distinct (y,j) in S(x)} beta(y) >= 1,  S(x)={(x_I, |I|)}
   diag rows (valid when |B|<m/6): for x in Z_P: sum_{j=1..5} beta(jx) >= 1
Layer-compressed (beta constant on unit orbits of Z_P).  Brute force over all multisets x (small P only).
Necessary for any counterexample at m=P*p' (gcd(p',30)=1).  If lambda(P) >= P/6 -> no counterexample for all such m.
"""
import sys, math, itertools
import numpy as np
from fractions import Fraction
from scipy.optimize import linprog

def layers(P):
    lay = {}
    for y in range(P): lay[y] = math.gcd(y, P) if y else P   # gcd(y,P), 0 -> P
    ids = sorted(set(lay.values()))
    idx = {g: i for i, g in enumerate(ids)}
    size = {g: sum(1 for y in range(P) if lay[y] == g) for g in ids}
    return lay, ids, idx, size

def lam(P, full=True, verbose=False):
    lay, ids, idx, size = layers(P)
    L = len(ids)
    rows = set()
    # diag rows
    for x in range(P):
        v = [0] * L
        for j in range(1, 6): v[idx[lay[(j * x) % P]]] += 1
        rows.add(tuple(v))
    if full:
        for xs in itertools.combinations_with_replacement(range(P), 6):
            pairs = {(0, 0)}
            for x in xs:
                pairs |= {((y + x) % P, j + 1) for (y, j) in pairs}
            pairs.discard((0, 0))
            v = [0] * L
            for (y, j) in pairs: v[idx[lay[y]]] += 1
            rows.add(tuple(v))
    rows = [r for r in rows]
    # dominated-row removal is skipped; LP is small
    Aub = -np.array(rows, float); bub = -np.ones(len(rows))
    c = np.array([size[g] for g in ids], float)
    res = linprog(c, A_ub=Aub, b_ub=bub, bounds=[(0, 1)] * L, method='highs')
    return res.fun, dict(zip(ids, res.x)), len(rows)

if __name__ == '__main__':
    for P in [int(a) for a in sys.argv[1:]]:
        v, sol, nr = lam(P)
        tag = 'OK(>=P/6)' if v >= P / 6 - 1e-9 else 'GAP'
        print(f"P={P}: lambda={v:.5f}  P/6={P/6:.5f}  ratio={v/(P/6):.4f} rows={nr} {tag}   beta by gcd: " + ", ".join(f"{g}:{b:.3f}" for g, b in sol.items()), flush=True)
