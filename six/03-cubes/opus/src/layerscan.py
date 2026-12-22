# For Z_{p^n} and layer sets T (A = {x != 0 : v_p(x) in T}), find minimal d with A d-cube-free (d<=dmax)
# and report when density > 1-1/d (=> counterexample to Conj 2 for every N divisible by lcm(p^n, d)).
import subprocess, itertools, sys
from fractions import Fraction as F
from math import lcm
def v(x,p):
    k=0
    while x%p==0: x//=p; k+=1
    return k
def free(m,d,B):
    try:
        out=subprocess.run(["./chk",str(m),str(d)]+[str(b) for b in B],capture_output=True,text=True,timeout=20).stdout
    except subprocess.TimeoutExpired: return None
    return out.startswith("FREE")
res=[]
for p,nmax in [(2,7),(3,4),(5,3)]:
    for n in range(2,nmax+1):
        m=p**n
        for r in range(1,n+1):
            for T in itertools.combinations(range(n),r):
                A=[x for x in range(1,m) if v(x,p) in T]; B=[x for x in range(m) if x==0 or v(x,p) not in T]
                dens=F(len(A),m)
                # minimal d with A d-cube-free; only interesting if dens > 1-1/d, i.e. d > 1/(1-dens)
                dlo=int(1/(1-dens))  # need d <= floor(1/(1-dens)) roughly; test d up to that bound
                for d in range(2, dlo+1):
                    if dens <= 1-F(1,d): continue
                    f=free(m,d,B)
                    if f is None: print("timeout",m,T,d,flush=True); break
                    if f:
                        res.append((p,n,T,d,dens)); print(f"COUNTEREXAMPLE: Z_{m}, layers T={T}, density {dens}={float(dens):.4f} > 1-1/{d}={float(1-F(1,d)):.4f}, d-cube-free; N multiple of {lcm(m,d)}",flush=True)
                        break
