"""Graded LP on Z_P (all grades 1).  If GLP(P) >= P/6 then for every M with gcd(M,30)=1, every set
B in Z_{PM} = Z_P x Z_M meeting all projective 6-cubes has |B| >= PM/6  (see REPORT, Theorem L).

beta(v) = |B cap ({v} x Z_M)| / M, unit-averaged over Z_P, so beta depends on g = gcd(v,P).
Rows:  graded cube u in Z_P^6:  sum over distinct pairs (u_I,|I|) of beta(u_I) >= 1
       diagonal  u in Z_P:      sum_{j=1..5} beta(j u) >= 1                       (Lemma 1)
       subgroup  h | P, P/h good: sum_{v in hZ_P} beta(v) >= (P/h)/6               (induction)
"""
import ctypes, math, os, sys, time
import numpy as np
from scipy.optimize import linprog
HERE = os.path.dirname(os.path.abspath(__file__))
lib = ctypes.CDLL(os.path.join(HERE, 'libgsep.so')); lib.gseparate.restype = ctypes.c_int
def divisors(n): return [g for g in range(1, n+1) if n % g == 0]
def phi(n): return sum(1 for k in range(1, n+1) if math.gcd(k, n) == 1)
def gsep(P, w, first, thr=1-1e-9, k=60, maxnodes=0, d=6):
    W = (ctypes.c_double * len(w))(*w); F = (ctypes.c_int * len(first))(*first)
    og = (ctypes.c_int * (k*d))(); ow = (ctypes.c_double * k)(); st = (ctypes.c_int * 2)()
    n = lib.gseparate(P, d, W, F, len(first), ctypes.c_double(thr), k, og, ow, ctypes.c_long(maxnodes), st)
    if n < 0: raise ValueError('P too large')
    return [(tuple(og[i*d:(i+1)*d]), ow[i]) for i in range(n)], st[0]
def pairs(u, P):
    S = {(0, 0)}
    for x in u: S |= {((v + x) % P, k + 1) for (v, k) in S}
    S.discard((0, 0)); return S
def solve(P, good=None, use_sub=True, use_diag=True, maxit=500, maxnodes=0, verbose=False):
    G = divisors(P); idx = {g: i for i, g in enumerate(G)}
    gc = [math.gcd(v, P) for v in range(P)]  # gcd(0,P)=P
    cost = np.array([phi(P // g) for g in G], float)
    rows, rhs, tags = [], [], []
    def add(pairset, r, tag):
        a = np.zeros(len(G))
        for (v, k) in pairset: a[idx[gc[v]]] += 1
        rows.append(a); rhs.append(r); tags.append(tag)
    if use_diag:
        for g in G: add({((j*g) % P, j) for j in range(1, 6)}, 1, ('diag', g))
    if use_sub and good is not None:
        for h in G:
            if h > 1 and (P // h) in good:
                a = np.zeros(len(G))
                for v in range(0, P, h): a[idx[gc[v]]] += 1
                rows.append(a); rhs.append((P // h) / 6); tags.append(('sub', h))
    seen = set()
    for it in range(maxit):
        res = linprog(cost, A_ub=-np.array(rows), b_ub=-np.array(rhs), bounds=[(0, 1)]*len(G), method='highs')
        beta = res.x; val = res.fun
        w = [0.0]*(7*P)
        for k in range(1, 7):
            for v in range(P): w[k*P + v] = beta[idx[gc[v]]]
        cubes, ab = gsep(P, w, [g for g in G], maxnodes=maxnodes)
        new = 0
        for u, wt in cubes:
            ps = pairs(u, P)
            key = tuple(sorted(__import__('collections').Counter(gc[v] for v, k in ps).items()))
            if key in seen: continue
            seen.add(key); add(ps, 1, ('cube', u)); new += 1
        if verbose: print(f'  it {it} val {val:.5f} new {new} ab {ab}', flush=True)
        if new == 0:
            return val, beta, G, rows, rhs, tags, res, not ab
    return val, beta, G, rows, rhs, tags, res, False
def smooth(n):
    for p in (2, 3, 5):
        while n % p == 0: n //= p
    return n == 1
if __name__ == '__main__':
    hi = int(sys.argv[1]); maxnodes = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    good = set()
    for P in range(1, hi+1):
        if not smooth(P): continue
        t = time.time()
        val, beta, G, rows, rhs, tags, res, comp = solve(P, good=good, maxnodes=maxnodes)
        ok = val >= P/6 - 1e-9
        if ok: good.add(P)
        bstr = ' '.join(f'{g}:{b:.4g}' for g, b in zip(G, beta) if b > 1e-9)
        print(f'P={P} GLP={val:.6f} P/6={P/6:.6f} ratio={val/(P/6):.4f} {"GOOD" if ok else "bad"} complete={comp} rows={len(rows)} t={time.time()-t:.1f}s | beta {bstr}', flush=True)
