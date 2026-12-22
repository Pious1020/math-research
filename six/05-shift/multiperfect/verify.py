"""Check all certificates with Python 3 alone, without network or search data."""
from collections import Counter
from fractions import Fraction
from math import gcd, prod
from pathlib import Path
import csv
import json
from lucas import check_large, check_small


HERE=Path(__file__).resolve().parent


def factor_small(n):
    out={}
    p=2
    while p*p<=n:
        while n%p==0:
            out[p]=out.get(p,0)+1
            n//=p
        p+=1
    if n>1:out[n]=1
    return out


def sigma(f):
    return prod(sum(p**j for j in range(e+1)) for p,e in f.items())


def allowed(h,A,B):
    g=gcd(A,B)
    if h%g:return False
    a,b,H=A//g,B//g,h//g
    return gcd(H,a*b)==1 and (H+a-b)%2==0


def records():
    data=json.loads((HERE/'witnesses.json').read_text())
    proved=set()
    seen=set()
    for r in data['records']:
        h,k,A,m,P=[r[i] for i in ['h','k','A','m','P']]
        assert min(h,k,A,m)>0 and (h,k) not in seen
        seen.add((h,k))
        fac=dict(r['factors'])
        assert len(fac)==len(r['factors'])
        for q,e in fac.items():
            assert q>=2 and e>=1
            check_small(q,data['table'],proved)
        B=prod(q**e for q,e in fac.items())
        afac=factor_small(A)
        assert sigma(fac)==m*B and m*A==k*sigma(afac)
        assert allowed(h,A,B)
        N=None
        if P is not None:
            assert A==h and B%A==0
            N=B//A-1
            assert gcd(N,A)==1
            pf=fac.copy()
            for q,e in afac.items():
                pf[q]-=e
                assert pf[q]>=0
                if not pf[q]:del pf[q]
            assert prod(q**e for q,e in pf.items())==N+1
            assert check_large(N,pf,P)
            assert k*(N+1)*sigma(afac)==m*B and A*N+h==B
        yield h,k,A,B,fac,N


def main():
    if not __debug__:raise ValueError('Enable assertions')
    allrows=list(records())
    only=set()
    examples=set()
    # For k = 1,2, the consecutive pairs (14,15), (5,6) suffice.
    for x,k in ((14,1),(5,2)):
        assert k*sigma(factor_small(x))==sigma(factor_small(x+1))
    primes={2,3,5,7}
    high_primes=primes.copy()
    for h,k,A,B,fac,N in allrows:
        if N is not None:
            examples.add((h,k))
            if h==1:
                primes.update(fac)
                primes.add(N)
            print('verified h',h,'k',k,'digits of n',len(str(A*N)))
        else:only.add((h,k))
        if h==1:high_primes.update(fac)
    assert all((1,k) in examples for k in range(3,11))
    assert (1,11) in only
    high_primes.update(primes)
    for S in (primes,high_primes):
        density=prod(Fraction(p-1,p) for p in S)
        print('excluded primes',len(S),'density lower endpoint',int(density*10**12),'/ 10^12')
    print('Direct examples',len(examples),'additional families',len(only))
    old={(int(r['h']),int(r['k'])) for r in csv.DictReader((HERE.parent/'families.csv').open())}
    new={(h,k) for _,k,A,B,_,_ in allrows for h in range(1,65) if k<=6 and allowed(h,A,B)}-old
    print('Extra pairs in the 64 by 6 grid',len(new),'of which direct examples',len(examples&new))
    print('New by k',sorted(Counter(k for h,k in new).items()))
    print('Total families',len(old|new),'total explicit pairs',len(old|{e for e in examples if e[1]<=6}))
    print('PASS')


if __name__=='__main__':main()

