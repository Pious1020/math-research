#!/usr/bin/env python3
"""Diagonal screen in FEASIBILITY form.
Is there B subset Z_m, 0 in B, |B| <= K=ceil(m/6)-1, meeting every D(x)={x,..,5x}  [+ L2 subgroup cuts for decided divisors]?
Infeasible => no counterexample at modulus m (rigorous).
usage: diag_screen.py proven_file lo hi [timelimit]
"""
import sys, time, math
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
from common import divisors, K_of

def diag_rows(m, d=6):
    seen = set(); rows = []
    for x in range(1, m):
        S = tuple(sorted({(j * x) % m for j in range(1, d)}))
        if 0 in S: continue          # contains 0 -> satisfied since 0 in B
        if S not in seen: seen.add(S); rows.append(S)
    return rows

def solve(m, proven, tl=300, d=6, extra_rows=()):
    K = K_of(m, d)
    rows = list(diag_rows(m, d)) + list(extra_rows)
    ri, ci = [], []
    for r, S in enumerate(rows):
        for x in S: ri.append(r); ci.append(x)
    nr = len(rows)
    cons = []
    if nr: cons.append(LinearConstraint(csr_matrix((np.ones(len(ri)), (ri, ci)), shape=(nr, m)), lb=np.ones(nr), ub=np.inf))
    cr, cc, cl = [], [], []; k = 0
    for h in divisors(m):
        if 1 < h < m and (h in proven):
            need = -(-h // d)
            for x in range(0, m, m // h): cr.append(k); cc.append(x)
            cl.append(need); k += 1
    if k: cons.append(LinearConstraint(csr_matrix((np.ones(len(cr)), (cr, cc)), shape=(k, m)), lb=np.array(cl, float), ub=np.inf))
    cons.append(LinearConstraint(csr_matrix(np.ones((1, m))), lb=-np.inf, ub=float(K)))
    lb = np.zeros(m); ub = np.ones(m); lb[0] = 1
    res = milp(c=np.ones(m), constraints=cons, integrality=np.ones(m), bounds=Bounds(lb, ub),
               options={"time_limit": tl, "presolve": True})
    return res

if __name__ == '__main__':
    proven_file, lo, hi = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    tl = int(sys.argv[4]) if len(sys.argv) > 4 else 300
    proven = set(int(l.split()[0]) for l in open(proven_file) if l.strip() and not l.startswith('#'))
    for m in range(lo, hi + 1):
        t0 = time.time()
        if math.gcd(m, 30) == 1:
            print(f"m={m} THM2", flush=True); proven.add(m); continue
        res = solve(m, proven, tl)
        dt = time.time() - t0
        if res.status == 2:
            print(f"m={m} DIAG-NONE infeasible K={K_of(m)} ({dt:.1f}s)", flush=True); proven.add(m)
        elif res.status == 0:
            B = [x for x in range(m) if res.x[x] > .5]
            print(f"m={m} DIAG-FEAS |B|={len(B)} K={K_of(m)} ({dt:.1f}s) B={B}", flush=True)
        else:
            print(f"m={m} DIAG-TIMEOUT status={res.status} ({dt:.1f}s)", flush=True)
