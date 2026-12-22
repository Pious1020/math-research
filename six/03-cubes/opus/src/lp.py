# Fractional covering number tau* of the projective-d-cube hypergraph on Z_N (convention: 0 in B forced),
# and of the diagonal hypergraph {x,..,(d-1)x}.  tau* >= N/d would give an LP (averaging) proof.
import sys, itertools, numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix, csr_matrix
def cubes(N,d):
    S=set()
    def rec(k,start,Q):
        if k==d: S.add(frozenset(Q-{0})); return
        for a in range(start,N):
            if (N-a)%N in Q: continue
            rec(k+1,a,Q|{(q+a)%N for q in Q})
    rec(0,1,frozenset([0])); return S
def minimal(sets):
    sets=sorted(sets,key=len); out=[]
    for s in sets:
        if not any(t<=s for t in out): out.append(s)
    return out
def tau_star(N,sets):
    # variables w_1..w_{N-1}; minimize sum; each set covered >=1
    m=len(sets); M=lil_matrix((m,N-1))
    for i,s in enumerate(sets):
        for x in s: M[i,x-1]=-1
    res=linprog(np.ones(N-1),A_ub=csr_matrix(M),b_ub=-np.ones(m),bounds=(0,1),method='highs')
    return res.fun+1, res  # +1 for element 0
N=int(sys.argv[1]); d=int(sys.argv[2])
C=minimal(cubes(N,d))
t,res=tau_star(N,C)
diag=[frozenset((j*x)%N for j in range(1,d)) for x in range(1,N)]
diag=[s for s in diag if 0 not in s]
t3,_=tau_star(N,minimal(set(diag)))
print(f"N={N} d={d} N/d={N/d:.3f} minimal cubes={len(C)} tau*(cubes)={t:.4f} tau*(diag)={t3:.4f}")
