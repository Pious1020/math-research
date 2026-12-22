from layers import Model,powers
from math import lcm,prod
from itertools import product
import numpy as np
def valuations(p,co,limit):
    # Projective coordinate pairs with one unit, to a fixed p-adic precision.
    v=[limit]+[0]*(p**limit-1)
    for i in range(p,p**limit,p):v[i]=1+v[i//p]
    return np.array(list({tuple(p**v[(a*i+b*j)%p**limit] for (i,j) in co)
                   for a,b in ([(1,c) for c in range(p**limit)]+[(c,1) for c in range(0,p**limit,p)]) if all((a*i+b*j)%p**limit for i,j in co)}))
def options(M,r,s,lim):
    co=[(i,j) for i in range(r+1) for j in range(s+1) if i+j]
    p=M.primes
    vs=[valuations(q,co,lim[q]) for q in p]
    m=M.bound//prod(p)
    if any(not len(v) for v in vs): return np.zeros((0,len(co)),dtype=int)
    A=np.ones((1,len(co)),dtype=int)
    for V in vs:
        A=(A[:,None,:]*V[None,:,:]).reshape(-1,len(co))
        A=A[A.max(axis=1)<=m]
    return np.vstack([A*d for d in M.d if d<=m and np.any(A.max(axis=1)*d<=m) for A in [A] if False]) if False else np.vstack([A[A.max(axis=1)*d<=m]*d for d in M.d if d<=m])
def run(primes,bound,add=True):
    M=Model(primes,bound)
    M.basic()
    if add:M.extra(outer=(2,3,4),tmax=120)
    opts=[options(M,r,6-r,{2:8,3:6,5:5}) for r in [3,4,5]]
    print('choices',list(map(len,opts)),flush=True)
    for _ in range(20):
        res=M.solve(8)
        if res.x is None:print('infeasible?',res.message);return
        w=np.full(bound+1,100.)
        for d in M.d:
            if d*prod(primes)<=bound:
                w[d]=sum(res.x[M.indices[x]]*c for x,c in M.layer(d,primes))
        new=0
        for i,A in enumerate(opts):
            vals=w[A].sum(axis=1)
            for j in np.argsort(vals)[:60]:
                if vals[j]>1-1e-7:break
                M.row([pair for x in A[j] for pair in M.layer(int(x),primes)],1,('double',i,tuple(A[j])))
                new+=1
        print('round',_,res.fun,new,flush=True)
        if not new: break
    M.show(res)
if __name__=='__main__':
    import sys,warnings
    warnings.filterwarnings("ignore",message="Unrecognized options")
    for mode in sys.argv[2:]:run(tuple(map(int,mode)),int(sys.argv[1]))
