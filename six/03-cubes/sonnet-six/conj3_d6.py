#!/usr/bin/env python3
"""Meng's Conjecture 3 (diagonal version) for d=6: is there B in Z_m, 0 in B, meeting every {x,2x,..,5x}, with |B| < m/6?
(No subgroup cuts here: pure diagonal problem.)  Exact ILP (HiGHS).  A hit at modulus m lifts to N=lcm(m,6)*t.
"""
import sys, math, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
def diag_min(m, d=6, tl=120):
    rows = [sorted({(j*x) % m for j in range(1, d)}) for x in range(1, m)]
    ri = [r for r, S in enumerate(rows) for _ in S]; ci = [x for S in rows for x in S]
    nr = len(rows)
    lb = np.zeros(m); ub = np.ones(m); lb[0] = 1
    cons = [LinearConstraint(csr_matrix((np.ones(len(ri)), (ri, ci)), shape=(nr, m)), lb=np.ones(nr), ub=np.inf)] if nr else []
    res = milp(c=np.ones(m), constraints=cons, integrality=np.ones(m), bounds=Bounds(lb, ub), options={"time_limit": tl})
    return int(round(res.fun)), [x for x in range(m) if res.x[x] > .5], res.status
def check_diag(m, B, d=6):
    Bs = set(B)
    return all(any((j*x) % m in Bs for j in range(1, d)) for x in range(1, m)) and 0 in Bs
if __name__ == '__main__':
    hi = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    for m in range(6, hi + 1):
        f, B, st = diag_min(m)
        if 6 * f < m:
            N = m * 6 // math.gcd(m, 6)
            assert check_diag(m, B)
            print(f"m={m}: diag-hitting set of size {f} < m/6={m/6:.2f}: B={B}  -> Conj 3 (d=6) fails at N={N}: |A_N|={N - f*N//m} > {5*N//6}", flush=True)
