#!/usr/bin/env python3
"""Construct and replay rigorous theta intervals for circulants. Python 3.10+.

The LP only proposes vectors. The verifier uses integers and fractions including
a rational enclosure for the DFT. Both signs of the antipodal distance are tested.
"""
from functools import lru_cache
from fractions import Fraction as F
from math import isqrt, factorial
from pathlib import Path
import argparse, gzip, json, random
if not __debug__: raise RuntimeError('Please enable assertions')
Q=10**16
M=10**12
def atan_bounds(q):
    s=sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(20))
    return s,s+F(1,41*q**41)
a,b=atan_bounds(5);c,d=atan_bounds(239)
lpi,hpi=16*a-4*d,16*b-4*c
pr=F(31415926535897932384626,10**22)
assert lpi>pr and hpi-pr < F(1,10**21)

@lru_cache(None)
def cos_table(n):
    # cos(2πj/n) in [(m-2)/Q,(m+2)/Q]. Fold the angles into [0,π].
    cuts=[]
    assert F(4**38,factorial(38))+F(1,10**21)<F(1,Q)
    for j in range(n//2+1):
        t=pr*2*j/n
        x=F(1)
        for i in range(18,0,-1):x=1-x*t*t/((2*i)*(2*i-1))
        cuts.append((x*Q).__floor__())
    return [cuts[min(j,n-j)] for j in range(n)]

@lru_cache(None)
def basis(n):
    t=cos_table(n)
    return [[(1 if 2*s==n else 2)*t[(k*s)%n] for s in range(1,n//2+1)]
             for k in range(n//2+1)]

def verify(n,mask,x):
    assert n>=2 and 0<=mask<2**(n//2)
    assert len(x)==n//2 and all(type(v) is int for v in x)
    assert all(v==0 or not ((mask>>i)&1) for i,v in enumerate(x))
    nz=[(i,v) for i,v in enumerate(x) if v]
    err=4*sum(abs(v) for _,v in nz)
    bottom=min(sum(row[i]*v for i,v in nz) for row in basis(n))-err
    # Increase the diagonal to absorb the exact residual, then renormalize.
    scale=max(M,(-bottom+Q-1)//Q)
    assert scale*Q+bottom>=0
    obj=scale+sum((1 if 2*i+2==n else 2)*v for i,v in nz)
    assert obj>0
    return F(obj,scale)

def solve(n,mask):
    import numpy as np
    from scipy.optimize import linprog
    k=np.arange(n//2+1)
    d=np.array([i+1 for i in range(n//2) if not ((mask>>i)&1)],dtype=int)
    x=[0]*(n//2)
    if len(d):
        w=np.where(2*d==n,1.,2.)
        z=np.cos((2*np.pi/n)*(k[:,None]*d))*w
        lr=linprog(-w,A_ub=-z,b_ub=np.ones(len(k)),bounds=(-1,1),method='highs',
                   options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
        assert lr.success
        for i,v in zip(d,lr.x): x[int(i)-1]=int(round(v*M))
    return x

def plan():
    rnd=random.Random(20261220)
    for n in range(3,17):
        yield n,list(range(1<<(n//2-1)))
    for n in (31,32,63,64,99,100,127,128,199,200,255,256):
        yield n,[rnd.getrandbits(n//2-1) for _ in range(16)]

def generate(filename):
    with gzip.open(filename,'wt') as f:
        for n,keys in plan():
            allbits=(1<<(n//2))-1
            for key in keys:
                other=key^allbits
                # For even n the high bit is the antipodal distance.
                f.write(json.dumps([n,key,solve(n,key),solve(n,other)],separators=(',',':'))+'\n')
                if n>16 and n%2==0:
                    pair=key^(1<<(n//2-1))
                    f.write(json.dumps([n,pair,solve(n,pair),solve(n,pair^allbits)],separators=(',',':'))+'\n')

def fixed(v,upper):
    x=int(v*10**10)+int(upper)
    return f'{x//10**10}.{x%10**10:010d}'

def replay(filename):
    summary=[]
    with gzip.open(filename,'rt') as f:
        for n,keys in plan():
            l,u,cnt=F(0),F(0),0
            maxwidth=F(0)
            masks=set()
            for key in keys:
                for k in ([key,key^(1<<(n//2-1))] if n>16 and n%2==0 else [key]):
                    nn,mask,first,second=json.loads(next(f))
                    assert nn==n and mask==k
                    other=mask^((1<<(n//2))-1)
                    a=verify(n,mask,first)
                    b=verify(n,other,second)
                    assert 0<a*b<=n
                    maxwidth=max(maxwidth,n/a-b,n/b-a)
                    l+=a+b; u+=n/a+n/b;cnt+=2
                    masks.update((mask,other))
            assert n>16 or len(masks)==1<<(n//2)==cnt
            z=isqrt(n*10**40)
            lower=fixed(l*10**20/cnt/(z+1),False)
            upper=fixed(u*10**20/cnt/z,True)
            rec=dict(n=n,count=cnt,exhaustive=n<=16,ratio_lower=lower,ratio_upper=upper,
                     individual_width_upper=fixed(maxwidth,True))
            summary.append(rec)
            print(n,cnt,lower,upper,rec['individual_width_upper'],flush=True)
        assert f.read()==''
    return summary
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--generate',action='store_true')
    args=p.parse_args()
    base=Path(__file__).resolve().parent
    file=base/'lp-vectors.jsonl.gz'
    if args.generate:generate(file)
    rows=replay(file)
    if args.generate:(base/'lp-results.json').write_text(json.dumps(rows,indent=2)+'\n')
    else:assert rows==json.loads((base/'lp-results.json').read_text())
    print('PASS',sum(r['count'] for r in rows),'checked LP intervals')
