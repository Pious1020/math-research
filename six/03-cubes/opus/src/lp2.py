import sys, numpy as np
from math import gcd
from scipy.optimize import linprog
from scipy.sparse import lil_matrix, csr_matrix
exec(open('lp.py').read().split("N=int(sys.argv[1])")[0])
def run(N,d,use_cubes):
    diag=[frozenset((j*x)%N for j in range(1,d)) for x in range(1,N)]
    diag=[s for s in diag if 0 not in s]
    sets=set(diag)
    if use_cubes: sets|=cubes(N,d)
    sets=minimal(sets)
    t,res=tau_star(N,sets)
    return t,res
for N in range(8,73,4):
    t,res=run(N,4,False)
    w=res.x
    cls={}
    for x in range(1,N): cls.setdefault(gcd(x,N),[]).append(round(w[x-1],3))
    print(N, "tau*diag=%.4f N/4=%d"%(t,N//4), {g:sorted(set(v)) for g,v in sorted(cls.items())} if N<=24 else "")
t,res=run(40,5,True); print("N=40 d=5 diag+cubes tau*=",t)
t,res=run(40,5,False); print("N=40 d=5 diag tau*=",t)
