"""Unit-symmetric LP lower bound for 6-cube hitting sets in Z_m.

Variables w_g (g | m, g < m): common value of b_y on the orbit O_g = {y : gcd(y,m) = g}, |O_g| = phi(m/g).
b_0 = 1.  Constraints (all valid for the unit-average of the indicator of any hitting set B with |B| < m/6):
  cube rows   : sum_{y in Sigma*(c)} b_y >= 1                 (B meets every 6-cube)
  diag rows   : sum_{y in {x,..,5x}} b_y >= 1                  (Lemma 1; needs |B| < m/6)
  subgroup    : sum_{y in hG} b_y >= ceil(m/(6h))  for h|m,h>1 (induction: theorem for the order m/h)
Objective: minimise sum_g phi(m/g) w_g + 1.  If optimum > ceil(m/6)-1 there is no hitting set of size < m/6.
"""
import ctypes, math, sys, os, time
import numpy as np
from fractions import Fraction
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
lib = ctypes.CDLL(os.path.join(HERE, 'libsep.so'))
lib.separate.restype = ctypes.c_int

def divisors(m): return [g for g in range(1, m+1) if m % g == 0]
def phi(n): return sum(1 for k in range(1, n+1) if math.gcd(k, n) == 1)

def sums(gens, m):
    S = {0}
    for x in gens: S = S | {(s + x) % m for s in S}
    return S

def cube_sumset(gens, m):  # nonempty index-subset sums, as a set
    S = {0}; out = set()
    for x in gens:
        new = {(s + x) % m for s in S}
        out |= new; S |= new
    return out

def separate(m, w_elem, first, thr=1.0 - 1e-9, k=40, maxnodes=0, d=6):
    W = (ctypes.c_double * m)(*w_elem)
    F = (ctypes.c_int * len(first))(*first)
    og = (ctypes.c_int * (k * d))(); ow = (ctypes.c_double * k)(); st = (ctypes.c_int * 2)()
    n = lib.separate(m, d, W, F, len(first), ctypes.c_double(thr), k, og, ow, ctypes.c_long(maxnodes), st)
    return [(tuple(og[i*d:(i+1)*d]), ow[i]) for i in range(n)], st[0], st[1]

def solve(m, sub_bound=None, use_diag=True, use_sub=True, verbose=False, maxit=400, maxnodes=0, d=6):
    """sub_bound(n) -> proven lower bound on hitting sets in Z_n (n<m). Default ceil(n/6)."""
    if sub_bound is None: sub_bound = lambda n: -(-n // 6)
    divs = [g for g in divisors(m) if g < m]
    idx = {g: i for i, g in enumerate(divs)}
    gcls = [math.gcd(y, m) for y in range(m)]
    cost = np.array([phi(m // g) for g in divs], float)
    rows = []; rhs = []; tags = []
    def add_set(S, r, tag):
        a = np.zeros(len(divs)); c0 = 0
        for y in S:
            g = gcls[y]
            if g == m: c0 += 1
            else: a[idx[g]] += 1
        rr = r - c0
        if rr <= 0: return False
        rows.append(a); rhs.append(rr); tags.append(tag); return True
    if use_diag:
        for g in divs:
            add_set({(j*g) % m for j in range(1, d)}, 1, ('diag', g))
    if use_sub:
        for h in divisors(m):
            if h == 1 or h == m: continue
            S = set(range(0, m, h))
            add_set(S, sub_bound(m // h), ('sub', h))
    seen = set()
    for it in range(maxit):
        if rows:
            res = linprog(cost, A_ub=-np.array(rows), b_ub=-np.array(rhs), bounds=[(0, 1)]*len(divs), method='highs')
            w = res.x; val = res.fun + 1
        else:
            w = np.zeros(len(divs)); val = 1
        welem = [1.0 if gcls[y] == m else w[idx[gcls[y]]] for y in range(m)]
        cubes, ab, nodes = separate(m, welem, divs, k=60, maxnodes=maxnodes, d=d)
        newc = 0
        for gens, wt in cubes:
            S = frozenset(cube_sumset(gens, m))
            key = frozenset(gcls[y] for y in S), tuple(sorted(__import__('collections').Counter(gcls[y] for y in S).items()))
            if key in seen: continue
            seen.add(key)
            if add_set(S, 1, ('cube', gens)): newc += 1
        if verbose: print(f'  it {it}: LP {val:.6f} cubes found {len(cubes)} new {newc} aborted {ab} nodes {nodes}', flush=True)
        if newc == 0 and not ab:
            return val, w, divs, rows, rhs, tags, True
        if newc == 0 and ab:
            return val, w, divs, rows, rhs, tags, False
    return val, w, divs, rows, rhs, tags, False

if __name__ == '__main__':
    for m in map(int, sys.argv[1:]):
        t = time.time()
        val, w, divs, rows, rhs, tags, complete = solve(m, verbose=False)
        need = -(-m // 6) - 1
        print(f'm={m} LP={val:.5f} need>{need} {"PROVED" if val > need + 1e-7 else "fails"} complete={complete} rows={len(rows)} t={time.time()-t:.1f}s', flush=True)
        print('   w:', {g: round(x, 4) for g, x in zip(divs, w) if x > 1e-9})
