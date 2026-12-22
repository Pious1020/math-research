"""Two-prime closure for exceptional H (677,678,679).
Prime p0 = largest prime <= 2H+1 forces Q1 = T*{a x, b x, a y, b y} for the lone flexible type.
For each smaller prime p', A must contain a config Q2 = T'*{...} of some type of p'.
Contradiction if for some p' no config Q2 is compatible with Q1 for any ratio T/T'=m/n."""
import sys
from math import gcd
from fractions import Fraction
sys.path.insert(0, '.')
from rigid_bf import flexible

def primes_upto(n):
    c = bytearray(n+1); out=[]
    for i in range(2,n+1):
        if not c[i]:
            out.append(i)
            for j in range(i*i,n+1,i): c[j]=1
    return out

def h(a,b): return max(a,b)//gcd(a,b)

def configs_of_type(a,b,H):
    res=[]
    for x in range(2,H+1):
        for y in range(1,x):
            if gcd(x,y)!=1: continue
            e=[a*x,b*x,a*y,b*y]
            if len(set(e))<4: continue
            if all(h(e[i],e[j])<=H for i in range(4) for j in range(i+1,4)):
                res.append((x,y,e))
    return res

def compatible(Q1, Q2, H):
    # exists lambda=T/T' s.t. every cross pair (q*lambda, r) has reduced height<=H
    q1, r1 = Q1[0], Q2[0]
    # lambda*q1/r1 = c/d  (c,d<=H coprime)
    for c in range(1,H+1):
        for d in range(1,H+1):
            if gcd(c,d)!=1: continue
            lam = Fraction(c,d)*Fraction(r1,q1)
            ok=True
            for q in Q1:
                for r in Q2:
                    f = lam*Fraction(q,r)   # (q*lam)/r reduced
                    if f.numerator>H or f.denominator>H:
                        ok=False;break
                if not ok:break
            if ok: return lam
    return None

for H in (677,678,679):
    P = primes_upto(2*H+1)
    p0 = max(P)
    Q1 = [650*26, 677*26, 650*25, 677*25]
    print('H',H,'p0',p0,flush=True)
    done=False
    for p in sorted([q for q in P if H<q<p0], reverse=True):
        g=2*H-p
        types=set()
        for t in range(H-g,H+1):
            if flexible(t,H):
                a,b=sorted((t,p-t))
                if b<=H and a>=p-H: types.add((a,b))
        allcfg=[]
        for (a,b) in sorted(types):
            for (x,y,e) in configs_of_type(a,b,H):
                allcfg.append(((a,b),(x,y),e))
        incompatible_all=True
        for (ty,xy,e) in allcfg:
            lam=compatible(Q1,e,H)
            if lam is not None:
                incompatible_all=False
                print('   p',p,'g',g,'type',ty,'cfg',xy,'compatible lam',lam)
                break
        print('p',p,'g',g,'#flex types',len(types),'#configs',len(allcfg),'ALL INCOMPATIBLE' if (allcfg and incompatible_all) else '',flush=True)
        if allcfg and incompatible_all:
            print('==> contradiction for H =',H,'via p0=',p0,'and p=',p); done=True; break
        if p < p0-80: break
    if not done: print('no closure found for',H)
