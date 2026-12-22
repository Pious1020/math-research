#!/usr/bin/env python3
"""For m = lo..hi: decide whether Z_m has a hitting set B (|B| < m/6) at length 6.

Step 1 (diag): ILP min |B| s.t. B meets every {x,..,5x} (x in Z_m, incl. x=0 -> 0 in B) and
        subgroup cuts |B ∩ H| >= ceil(|H|/6).  If min >= m/6 -> NO counterexample at m (rigorous, ILP optimal).
Step 2 (cubes, only m <= 128): full CEGAR with all cubes (cegar.run).
Cuts use the minimal-counterexample hypothesis: valid because every smaller modulus was already decided 'none'.
usage: sweep.py lo hi [step1_only]
"""
import sys, time, math
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
import cegar

def divisors(n): return [k for k in range(1, n + 1) if n % k == 0]

def diag_master(m, d=6, tl=120, proven=None):
    rows = []
    for x in range(1, m):
        rows.append(sorted({(j * x) % m for j in range(1, d)}))
    ri, ci = [], []
    for r, S in enumerate(rows):
        for x in S: ri.append(r); ci.append(x)
    nr = len(rows)
    cons = []
    if nr:
        cons.append(LinearConstraint(csr_matrix((np.ones(len(ri)), (ri, ci)), shape=(nr, m)), lb=np.ones(nr), ub=np.inf))
    cr, cc, cl = [], [], []
    k = 0
    for h in divisors(m):
        if 1 < h < m:
            need = -(-h // d)
            if proven is not None and h not in proven: need = 1
            if need > 1:
                for x in range(0, m, m // h): cr.append(k); cc.append(x)
                cl.append(need); k += 1
    if k:
        cons.append(LinearConstraint(csr_matrix((np.ones(len(cr)), (cr, cc)), shape=(k, m)), lb=np.array(cl, float), ub=np.inf))
    lb = np.zeros(m); ub = np.ones(m); lb[0] = 1
    res = milp(c=np.ones(m), constraints=cons, integrality=np.ones(m), bounds=Bounds(lb, ub),
               options={"time_limit": tl, "presolve": True})
    return res

def load_proven(files):
    pr = set()
    for f in files:
        try:
            for line in open(f):
                if any(k in line for k in ('DIAG-NONE', 'CUBES-NONE', 'THM2')):
                    pr.add(int(line.split()[0].split('=')[1]))
        except FileNotFoundError:
            pass
    return pr

import os
def decide(m, proven, tl_diag=int(os.environ.get('SWEEP_TL_DIAG', 600)), tl_master=int(os.environ.get('SWEEP_TL_MASTER', 600))):
    """Return one of NONE-diag / NONE-cubes / COUNTEREXAMPLE / INCOMPLETE and update nothing."""
    if math.gcd(m, 30) == 1:
        return 'THM2', None
    thr = -(-m // 6) - 1
    res = diag_master(m, tl=tl_diag, proven=proven)
    if res.status == 0 and int(round(res.fun)) > thr:
        return 'DIAG-NONE', int(round(res.fun))
    if m > 512:
        return 'NEEDS-CUBES', None
    r = cegar.run(m, 6, None, verbose=False, proven=proven, time_limit_master=tl_master)
    if r is None: return 'INCOMPLETE', None
    if r[1] is None: return 'CUBES-NONE', r[0]
    return 'COUNTEREXAMPLE', r[1]

if __name__ == '__main__':
    # usage: sweep.py m1 m2 ... [--prev logfile ...]   (list mode, increasing order recommended)
    args = sys.argv[1:]
    prev = []
    if '--prev' in args:
        k = args.index('--prev'); prev = args[k+1:]; args = args[:k]
    ms = [int(a) for a in args]
    proven = load_proven(prev) | set(range(1, 7))
    print("preloaded proven:", len(proven), flush=True)
    for m in ms:
        t0 = time.time()
        tag, val = decide(m, proven)
        if tag in ('THM2', 'DIAG-NONE', 'CUBES-NONE'): proven.add(m)
        print(f"m={m} {tag} {val if tag!='COUNTEREXAMPLE' else ''} ({time.time()-t0:.1f}s)" + (f" B={val}" if tag=='COUNTEREXAMPLE' else ''), flush=True)
