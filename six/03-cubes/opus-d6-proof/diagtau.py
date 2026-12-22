"""sigma_diag(n) = min |S|, S subset Z_n, 0 in S, S meets {x,2x,..,5x} for every x in Z_n (x != 0).
Proved lower bound = ceil(milp dual bound) (exact when status optimal).  Output: n lb ub status"""
import sys, json, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
def sigma(n, k=5, tl=60):
    ri, ci = [], []
    r = 0
    rows = set()
    for x in range(1, n):
        S = frozenset((j*x) % n for j in range(1, k+1))
        if 0 in S or S in rows: continue
        rows.add(S)
        for y in S: ri.append(r); ci.append(y)
        r += 1
    if r == 0: return 1, 1, 0, [0]
    A = csr_matrix((np.ones(len(ri)), (ri, ci)), shape=(r, n))
    lb = np.zeros(n); lb[0] = 1
    res = milp(np.ones(n), constraints=LinearConstraint(A, lb=1, ub=np.inf), integrality=np.ones(n),
               bounds=Bounds(lb, np.ones(n)), options={'time_limit': tl})
    dual = getattr(res, 'mip_dual_bound', None)
    if res.status == 0: return int(round(res.fun)), int(round(res.fun)), 0, [y for y in range(n) if res.x[y] > .5]
    lbv = int(np.ceil(dual - 1e-6)) if dual is not None else 1
    return lbv, (int(round(res.fun)) if res.x is not None else n), res.status, None
if __name__ == '__main__':
    lo, hi = int(sys.argv[1]), int(sys.argv[2]); tl = float(sys.argv[3]) if len(sys.argv) > 3 else 60
    out = {}
    for n in range(lo, hi+1):
        l, u, st, S = sigma(n, tl=tl)
        out[n] = [l, u]
        print(n, l, u, st, flush=True)
    json.dump(out, open(f'sigma_diag_{lo}_{hi}.json', 'w'))
