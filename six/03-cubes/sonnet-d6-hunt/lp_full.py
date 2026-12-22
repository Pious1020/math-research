#!/usr/bin/env python3
"""Full LP relaxation (all 6-cube rows, unit-orbit compressed) of the d=6 hitting-set problem at modulus m.

Variables beta_l in [0,1], one per gcd-layer l of Z_m (beta is WLOG constant on unit orbits by averaging).
Rows: diag D(x) [valid for a counterexample], subgroup cuts [decided divisors], and ALL 6-cube rows via a weighted DFS oracle.
LP value > K = ceil(m/6)-1  =>  no counterexample at m  (modulo float; certified separately).
usage: lp_full.py proven_file m1 m2 ...
"""
import sys, os, time, math, ctypes, subprocess
import numpy as np
from scipy.optimize import linprog
HERE = os.path.dirname(os.path.abspath(__file__))

def _lib():
    src = os.path.join(HERE, 'wcube.c'); so = os.path.join(HERE, 'libwcube.so')
    if (not os.path.exists(so)) or os.path.getmtime(so) < os.path.getmtime(src):
        subprocess.check_call(['cc', '-O2', '-shared', '-fPIC', '-o', so, src])
    lib = ctypes.CDLL(so)
    lib.find_wcubes.restype = ctypes.c_int
    lib.find_wcubes.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double),
                                ctypes.c_double, ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double),
                                ctypes.c_long, ctypes.POINTER(ctypes.c_int)]
    return lib
LIB = None

def divisors(n): return [k for k in range(1, n + 1) if n % k == 0]

def lp_value(m, proven=(), verbose=False, maxout=400, thr_eps=1e-7, maxiter=2000, tl=3000):
    global LIB
    if LIB is None: LIB = _lib()
    t0 = time.time()
    gs = sorted(set(math.gcd(x, m) for x in range(1, m))) + [m]    # layers: gcd values; m <-> {0}
    idx = {g: i for i, g in enumerate(gs)}
    L = len(gs)
    layer_of = [idx[math.gcd(x, m) if x else m] for x in range(m)]
    size = np.zeros(L)
    for x in range(m): size[layer_of[x]] += 1
    rows = {}            # tuple(coeff over layers) -> True
    def add_set(S):
        v = [0] * L
        for y in S: v[layer_of[y]] += 1
        rows[tuple(v)] = True
    for x in range(1, m):
        add_set({(j * x) % m for j in range(1, 6)} - {0})
    cuts = []
    for h in divisors(m):
        if 1 < h < m and h in proven:
            v = [0] * L
            for y in range(0, m, m // h): v[layer_of[y]] += 1
            cuts.append((v, -(-h // 6)))
    lb = np.zeros(L); ub = np.ones(L); lb[idx[m]] = 1.0     # beta_0 = 1
    it = 0
    val = None
    while it < maxiter:
        it += 1
        Aub = [-np.array(r, float) for r in rows] + [-np.array(v, float) for v, need in cuts]
        bub = [-1.0] * len(rows) + [-float(need) for v, need in cuts]
        res = linprog(size, A_ub=np.array(Aub), b_ub=np.array(bub), bounds=list(zip(lb, ub)), method='highs')
        if res.status != 0: raise RuntimeError(res.message)
        beta = res.x; val = res.fun
        lw = (ctypes.c_double * L)(*beta)
        lo = (ctypes.c_int * m)(*layer_of)
        gens = (ctypes.c_int * (8 * maxout))(); costs = (ctypes.c_double * maxout)(); st = ctypes.c_int(0)
        n = LIB.find_wcubes(m, L, lo, lw, 1.0 - thr_eps, maxout, gens, costs, 10**10, ctypes.byref(st))
        if verbose: print(f"  it={it} lp={val:.5f} rows={len(rows)} violated={n} t={time.time()-t0:.1f}s", flush=True)
        if n == 0: break
        if st.value: print("  oracle aborted (node limit)!", flush=True)
        newrows = 0
        for i in range(n):
            g = [gens[i * 8 + j] for j in range(6)]
            S = set()
            for mask in range(1, 64):
                S.add(sum(g[k] for k in range(6) if mask >> k & 1) % m)
            v = [0] * L
            for y in S: v[layer_of[y]] += 1
            tv = tuple(v)
            if tv not in rows: rows[tv] = True; newrows += 1
        if newrows == 0: break
        if time.time() - t0 > tl: print("  TIME LIMIT", flush=True); break
    return val, dict(zip(gs, beta)), len(rows), it

if __name__ == '__main__':
    pf = sys.argv[1]
    proven = set(int(l.split()[0]) for l in open(pf) if l.strip() and not l.startswith('#'))
    for m in [int(a) for a in sys.argv[2:]]:
        t = time.time()
        K = -(-m // 6) - 1
        val, beta, nr, it = lp_value(m, proven)
        print(f"m={m}: LP={val:.4f}  m/6={m/6:.4f}  K={K}  {'LP>K: REFUTED' if val > K + 1e-6 else 'LP<=K (gap)'}  rows={nr} its={it} ({time.time()-t:.1f}s)", flush=True)
