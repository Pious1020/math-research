# min |S|, S subset Z_p\{0}, S meets {x,2x,..,kx} for every x != 0.  (diag hitting number)
import sys, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
k = int(sys.argv[1])
for p in map(int, sys.argv[2:]):
    A = lil_matrix((p-1, p-1))
    for x in range(1, p):
        for j in range(1, k+1): A[x-1, (j*x) % p - 1] = 1
    res = milp(np.ones(p-1), constraints=LinearConstraint(A.tocsr(), lb=1, ub=np.inf), integrality=np.ones(p-1),
               bounds=Bounds(0, 1), options={'time_limit': 120})
    S = [i+1 for i in range(p-1) if res.x[i] > 0.5]
    print(f'k={k} p={p} min={res.fun:.0f} (p-1)/k={(p-1)/k:.2f} status={res.status} S={S}', flush=True)
