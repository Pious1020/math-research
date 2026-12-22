#!/usr/bin/env python3
"""CEGAR (implicit hitting set) search: is there B subset Z_m, 0 in B, |B| < m/6, hitting every 6-cube?

Master problem: HiGHS ILP (scipy.optimize.milp) minimising |B| under the cube constraints found so far
(closed under the unit group of Z_m) plus
  * diagonal sets {x,..,5x} (Meng case split; valid because |B|<m/6, see REPORT Lemma 1),
  * subgroup cuts |B ∩ H| >= tau(|H|) for proper subgroups H (valid by minimality of m; tau known from
    earlier runs, default ceil(h/6) which is valid iff no counterexample exists at modulus h).
Oracle: cubefind.c (exact DFS; when it returns no cube, B is a hitting set).

usage: cegar.py m [--target T] [--tau tau.json]
Prints tau(m) = exact minimum hitting-set size if it terminates, and a witness B.
"""
import sys, json, time, ctypes, os, math, random
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
lib = ctypes.CDLL(os.path.join(HERE, 'libcubefind2.so'))
lib.find_cubes.restype = ctypes.c_int
lib.find_cubes.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint64), ctypes.c_int,
                           ctypes.POINTER(ctypes.c_uint64), ctypes.c_long, ctypes.c_uint64, ctypes.POINTER(ctypes.c_int)]
WORDS = 16

def find_cubes(m, d, Bset, maxout=64, maxnodes=10**10, seed=1):
    """Exact DFS (cubefind.c). Returns (list of int masks of nonempty-sum sets, status); status 0 = exhausted."""
    assert m <= 64 * WORDS
    bm = 0
    for b in Bset: bm |= 1 << b
    nw = (m + 63) // 64
    arr = (ctypes.c_uint64 * nw)(*[(bm >> (64 * i)) & ((1 << 64) - 1) for i in range(nw)])
    buf = (ctypes.c_uint64 * (WORDS * maxout))()
    st = ctypes.c_int(0)
    n = lib.find_cubes(m, d, arr, maxout, buf, maxnodes, seed, ctypes.byref(st))
    res = []
    for i in range(n):
        v = 0
        for j in range(WORDS): v |= buf[i * WORDS + j] << (64 * j)
        res.append(v)
    return res, st.value

def units(m):
    return [u for u in range(1, m) if math.gcd(u, m) == 1] or [1]

def mask_bits(v):
    out = []
    i = 0
    while v:
        if v & 1: out.append(i)
        v >>= 1; i += 1
    return out

ORBIT_CAP = None   # if set, use at most this many units (memory control)

def orbit_masks(v, m, U):
    bits = mask_bits(v)
    seen = set()
    if ORBIT_CAP and len(U) > ORBIT_CAP:
        import random
        U = [1] + random.Random(v).sample(U, ORBIT_CAP - 1)
    for u in U:
        mm = 0
        for x in bits: mm |= 1 << ((u * x) % m)
        seen.add(mm)
    return seen

def divisors(n):
    return [k for k in range(1, n + 1) if n % k == 0]

def run(m, d=6, tau=None, verbose=True, time_limit_master=600, maxiter=100000, target=None, proven=None, use_diag=True, use_cuts=True, feasibility=False, maxout=48, seed2=False):
    tau = tau or {}
    t0 = time.time()
    U = units(m)
    rows = set()
    # diagonals D_{d-1}(x)
    for x in (range(1, m) if use_diag else []):
        mm = 0
        for j in range(1, d): mm |= 1 << ((j * x) % m)
        rows.add(mm)
    if seed2:   # all cubes (x^a y^b), a+b=d, as initial rows (strong, few distinct sums)
        for x in range(1, m):
            for y in range(x, m):
                for a in range(1, d):
                    b = d - a
                    mm = 0; zero = False
                    for i in range(a + 1):
                        for j in range(b + 1):
                            if i == 0 and j == 0: continue
                            t = (i * x + j * y) % m
                            if t == 0: zero = True; break
                            mm |= 1 << t
                        if zero: break
                    if not zero: rows.add(mm)
    # subgroup cuts
    cuts = []
    for h in (divisors(m) if use_cuts else []):
        if 1 < h < m:
            step = m // h
            H = list(range(0, m, step))
            need = tau.get(h, -(-h // d))
            if proven is not None and h not in proven: need = 1
            if need > 1: cuts.append((H, need))
    thr = target if target is not None else (-(-m // d) - 1)   # |B| <= ceil(m/d)-1  <=> |B| < m/d
    best = None
    it = 0
    seed = 1
    while it < maxiter:
        it += 1
        rl = sorted(rows)
        ri, ci = [], []
        for r, v in enumerate(rl):
            for x in mask_bits(v):
                ri.append(r); ci.append(x)
        nr = len(rl)
        A = csr_matrix((np.ones(len(ri)), (ri, ci)), shape=(nr, m))
        cons = [LinearConstraint(A, lb=np.ones(nr), ub=np.inf)]
        if cuts:
            ri2, ci2, lbs = [], [], []
            for r, (H, need) in enumerate(cuts):
                for x in H: ri2.append(r); ci2.append(x)
                lbs.append(need)
            cons.append(LinearConstraint(csr_matrix((np.ones(len(ri2)), (ri2, ci2)), shape=(len(cuts), m)), lb=np.array(lbs, float), ub=np.inf))
        lb = np.zeros(m); ub = np.ones(m); lb[0] = 1
        if feasibility:
            cons.append(LinearConstraint(csr_matrix(np.ones((1, m))), lb=-np.inf, ub=float(thr)))
            res = milp(c=np.zeros(m), constraints=cons, integrality=np.ones(m), bounds=Bounds(lb, ub),
                       options={"time_limit": time_limit_master, "presolve": True})
            if res.status == 2:   # infeasible
                if verbose: print(f"m={m}: NONE: infeasible with |B|<={thr} after {it} iters, rows={len(rows)}, {time.time()-t0:.1f}s", flush=True)
                return thr + 1, None
            if res.status == 0 and res.x is not None:
                B = [x for x in range(m) if res.x[x] > 0.5]
                cubes, st = find_cubes(m, d, B, maxout=maxout, seed=seed); seed += 1
                if not cubes:
                    if verbose: print(f"m={m}: COUNTEREXAMPLE FOUND |B|={len(B)} < m/6={m/6:.2f} B={B}", flush=True)
                    return len(B), B
                for v in cubes:
                    for mm in orbit_masks(v, m, U):
                        rows.add(mm)
                continue
            return None
        res = milp(c=np.ones(m), constraints=cons, integrality=np.ones(m), bounds=Bounds(lb, ub),
                   options={"time_limit": time_limit_master, "presolve": True})
        if res.status != 0 and res.x is None:
            if verbose: print(f"  master status {res.status} {res.message}", flush=True)
            return None
        obj = int(round(res.fun))
        if res.status == 1:  # time limit: only a lower bound / feasible solution
            if verbose: print("  master time limit; abort", flush=True)
            return None
        if obj > thr:
            if verbose: print(f"m={m}: NONE: master min {obj} > {thr} (= ceil(m/6)-1) after {it} iters, rows={len(rows)}, {time.time()-t0:.1f}s", flush=True)
            return obj, None
        B = [x for x in range(m) if res.x[x] > 0.5]
        cubes, st = find_cubes(m, d, B, maxout=48, seed=seed); seed += 1
        if not cubes:
            if verbose: print(f"m={m}: COUNTEREXAMPLE FOUND |B|={obj} < m/6={m/6:.2f} B={B} iters={it} rows={len(rows)} {time.time()-t0:.1f}s", flush=True)
            return obj, B
        new = 0
        for v in cubes:
            for mm in orbit_masks(v, m, U):
                if mm not in rows:
                    rows.add(mm); new += 1
        if verbose and it % 10 == 1:
            print(f"  it={it} obj={obj} rows={len(rows)} (+{new}) t={time.time()-t0:.1f}s", flush=True)
    return None

if __name__ == '__main__':
    m = int(sys.argv[1])
    tau = {}
    p = os.path.join(HERE, 'tau.json')
    if os.path.exists(p):
        tau = {int(k): v for k, v in json.load(open(p)).items()}
    target = None
    if '--target' in sys.argv:
        target = int(sys.argv[sys.argv.index('--target') + 1])
    r = run(m, 6, tau, target=target)
    print(m, r)
