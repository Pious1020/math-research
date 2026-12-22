# tau*(diag): fractional cover of {x,2x,...,(d-1)x} (x!=0, sets avoiding 0) with 0 forced into B.
# If tau*(diag) >= N/d then Meng's case split + averaging proves Conj 2 for (N,d).
import sys, numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
def tau(N,d):
    rows=[];cols=[];seen=set();r=0
    for x in range(1,N):
        s=frozenset((j*x)%N for j in range(1,d))
        if 0 in s or s in seen: continue
        seen.add(s)
        for e in s: rows.append(r); cols.append(e-1)
        r+=1
    M=coo_matrix((-np.ones(len(rows)),(rows,cols)),shape=(r,N-1)).tocsr()
    res=linprog(np.ones(N-1),A_ub=M,b_ub=-np.ones(r),bounds=(0,1),method='highs')
    return res.fun+1
d=int(sys.argv[1]); Nmax=int(sys.argv[2])
bad=[]
for N in range(d,Nmax+1,d):
    t=tau(N,d)
    if t < N/d - 1e-9: bad.append((N,round(t,3),N//d))
print(f"d={d}: N<= {Nmax}: cases with tau*(diag) < N/d:", bad[:40], "count",len(bad))
