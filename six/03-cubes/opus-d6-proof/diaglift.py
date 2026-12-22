"""Diagonal-lift LP on Z_P (multiplicity counting):  minimise sum_v beta(v) s.t.
   sum_{j=1..5} beta(j u) >= 1 for all u   [+ optional subgroup rows sum_{hZ_P} beta >= (P/h)/6 for good P/h].
Unit-symmetric: beta depends on gcd(v,P).  Value >= P/6  <=>  P is 'diag-good'."""
import sys, math, json
import numpy as np
from scipy.optimize import linprog
def divisors(n):
    out = []; i = 1
    while i*i <= n:
        if n % i == 0: out += [i] if i*i == n else [i, n//i]
        i += 1
    return sorted(out)
def phi(n):
    r = n; m = n; p = 2
    while p*p <= m:
        if m % p == 0:
            while m % p == 0: m //= p
            r -= r // p
        p += 1
    if m > 1: r -= r // m
    return r
def smooth(n):
    for p in (2, 3, 5):
        while n % p == 0: n //= p
    return n == 1
def solve(P, good=None):
    G = divisors(P); idx = {g: i for i, g in enumerate(G)}
    cost = np.array([phi(P // g) for g in G], float)
    A, b, tags = [], [], []
    for g in G:
        a = np.zeros(len(G))
        for j in range(1, 6): a[idx[math.gcd(j*g, P)]] += 1
        A.append(a); b.append(1); tags.append(('diag', g))
    if good is not None:
        for h in G:
            if h > 1 and P // h in good:
                a = np.zeros(len(G))
                for g in G:
                    if g % h == 0: a[idx[g]] = phi(P // g)
                A.append(a); b.append(P / h / 6); tags.append(('sub', h))
    res = linprog(cost, A_ub=-np.array(A), b_ub=-np.array(b), bounds=[(0, 1)]*len(G), method='highs')
    return res.fun, res, G, A, b, tags
if __name__ == '__main__':
    hi = int(sys.argv[1]); use_sub = '--sub' in sys.argv
    good = set(); bad = []
    Ps = sorted(n for n in range(1, hi+1) if smooth(n))
    for P in Ps:
        val = solve(P, good if use_sub else None)[0]
        if val >= P/6 - 1e-9: good.add(P)
        else: bad.append(P)
    def fac(n):
        e = []
        for p in (2, 3, 5):
            k = 0
            while n % p == 0: n //= p; k += 1
            e.append(k)
        return tuple(e)
    print('good:', sorted(good))
    print('good exponents (a,b,c):', sorted(fac(P) for P in good))
    print('n bad', len(bad), 'first bad', bad[:40])
